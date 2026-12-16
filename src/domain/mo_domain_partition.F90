!> \file mo_domain_partition.F90
!> \copydoc mo_domain_partition

!> \brief Divide a land domain into disjoint rectangles of complete storage chunks.
!! \details The only global spatial information is a histogram of active cells.
!! Each rank follows its own path through the same deterministic bisection tree.
!> \ingroup f_domain
module mo_domain_partition
  use mo_kind, only: i4, i8, dp
#ifdef MHM_WITH_MPI
  use mpi_f08, only: MPI_Comm, MPI_COMM_WORLD, MPI_Comm_dup, MPI_Comm_free, MPI_Comm_rank, &
                     MPI_Comm_size, MPI_Initialized, MPI_Allreduce, MPI_INTEGER8, MPI_SUM
#endif
#ifdef MHM_WITH_ZARR
  use mo_zarr, only: zarr_tile_counts, is_zarr
#endif
  implicit none
  private
  public :: partition_t, split_tiles

  !> \brief Domain-owned MPI context and one-based window in file order.
  type partition_t
    integer(i4) :: rank = 0, workers = 1
    integer(i4), allocatable :: first(:), count(:), extent(:), chunks(:)
    integer(i8) :: expected_cells = 0
    logical :: profile = .false. !< opt-in per-rank wall-clock diagnostics
    integer(i8) :: read_ticks = 0, write_ticks = 0, start_ticks = 0, loop_ticks = 0
#ifdef MHM_WITH_MPI
    type(MPI_Comm) :: comm
#endif
  contains
    procedure :: init => partition_init
    procedure :: select_window
    procedure :: validate
    procedure :: empirical_ranks
    procedure :: report
    procedure :: destroy => partition_destroy
  end type
contains

  !> \brief A serial library caller need not initialize MPI.
  subroutine partition_init(self)
    class(partition_t), intent(inout) :: self !< domain partition
    character(8) :: flag
#ifdef MHM_WITH_MPI
    logical :: active
    integer :: ierr
#endif
    call get_environment_variable("MHM_IO_TIMING",flag)
    self%profile = flag == "1"
    self%read_ticks = 0
    self%write_ticks = 0
    if (self%profile) call system_clock(self%start_ticks)
#ifdef MHM_WITH_MPI
    call MPI_Initialized(active,ierr)
    if (.not.active) return
    call MPI_Comm_size(MPI_COMM_WORLD,self%workers,ierr)
    if (self%workers == 1) return
    call MPI_Comm_dup(MPI_COMM_WORLD,self%comm,ierr)
    call MPI_Comm_rank(self%comm,self%rank,ierr)
#endif
  end subroutine

  !> \brief Choose the rank's local section before any raster payload is read.
  subroutine select_window(self,path,name)
    class(partition_t), intent(inout) :: self !< domain partition
    character(*), intent(in) :: path !< meteorological store
    character(*), intent(in) :: name !< reference variable
#ifdef MHM_WITH_ZARR
    integer(i4), allocatable :: cells(:,:)
    integer(i4) :: lower(2), upper(2)
    if (.not.is_zarr(path)) error stop "MPI requires a Zarr precipitation store"
    allocate(self%extent(2),self%chunks(3))
    call zarr_tile_counts(path,name,cells,self%extent,self%chunks)
    self%expected_cells = sum(int(cells,i8))
    call split_tiles(cells,self%workers,self%rank,lower,upper)
    self%first = 1 + (lower-1)*self%chunks(:2)
    self%count = min(upper*self%chunks(:2),self%extent)-self%first+1
#else
    error stop "Distributed land runs require MHM_WITH_ZARR"
#endif
  end subroutine

  !> \brief Bisect on whole tile boundaries, balancing wet cells and I/O cost.
  !! \details One tile of I/O is weighted like one additional active cell.
  !! Each child must retain at least as many nonempty tiles as ranks.
  subroutine split_tiles(cells,workers,rank,lower,upper)
    integer(i4), intent(in) :: cells(:,:) !< number of active cells per (x,y) tile
    integer(i4), intent(in) :: workers !< communicator size
    integer(i4), intent(in) :: rank !< zero-based process index
    integer(i4), intent(out) :: lower(2) !< first tile in each direction, one-based
    integer(i4), intent(out) :: upper(2) !< last tile in each direction, inclusive
    integer(i4) :: n, local_rank, left, axis, cut, best_axis, best_cut, occupied, total_occupied, hi(2)
    integer(i8) :: total, weight
    real(dp) :: score, best
    if (workers < 1 .or. rank < 0 .or. rank >= workers .or. count(cells>0)<workers) &
      error stop "Invalid rank or insufficient active chunks"
    lower = 1
    upper = shape(cells)
    n = workers
    local_rank = rank
    do while (n > 1)
      left = n/2
      best = huge(1.0_dp)
      best_axis = 0
      associate (region => cells(lower(1):upper(1),lower(2):upper(2)))
        total = sum(int(region,i8)) + size(region,kind=i8)
        total_occupied = count(region>0)
      end associate
      do axis=1,2
        hi = upper
        do cut=lower(axis),upper(axis)-1
          hi(axis) = cut
          associate (part => cells(lower(1):hi(1),lower(2):hi(2)))
            occupied = count(part>0)
            if (occupied < left .or. total_occupied-occupied < n-left) cycle
            weight = sum(int(part,i8)) + size(part,kind=i8)
          end associate
          score = abs(real(weight,dp)/real(total,dp) - real(left,dp)/n)
          if (score < best) then
            best = score
            best_axis = axis
            best_cut = cut
          end if
        end do
      end do
      if (best_axis == 0) error stop "No admissible rectangular split"
      if (local_rank < left) then
        upper(best_axis) = best_cut
        n = left
      else
        lower(best_axis) = best_cut+1
        local_rank = local_rank-left
        n = n-left
      end if
    end do
  end subroutine

  !> \brief Check global coverage with a scalar reduction, without collecting fields.
  subroutine validate(self,local_cells)
    class(partition_t), intent(in) :: self !< domain partition
    integer(i8), intent(in) :: local_cells !< number of active local cells
#ifdef MHM_WITH_MPI
    integer(i8) :: global_cells
    integer :: ierr
    if (self%workers == 1) return
    call MPI_Allreduce(local_cells,global_cells,1,MPI_INTEGER8,MPI_SUM,self%comm,ierr)
    if (global_cells /= self%expected_cells) error stop "Inconsistent domain and chunk mask counts"
#endif
  end subroutine

  !> \brief Exact empirical probabilities for sorted local samples.
  !! \details Exchange sorted ranges, not rasters. Regular samples determine
  !! splitters. An exclusive prefix sum supplies the global index of each
  !! range. Send only the next value and probability across tied boundaries.
  subroutine empirical_ranks(self,values,permutation,probability)
    use mo_orderpack, only: sort_index
    use mo_utils, only: eq
#ifdef MHM_WITH_MPI
    use mpi_f08, only: MPI_Allgather, MPI_Alltoall, MPI_Alltoallv, MPI_Exscan, MPI_Recv, MPI_Send, &
      MPI_DOUBLE_PRECISION, MPI_INTEGER, MPI_STATUS_IGNORE
#endif
    class(partition_t), intent(in) :: self !< domain partition
    real(dp), intent(in) :: values(:) !< slope of local active cells
    integer(i4), intent(in) :: permutation(:) !< indices in ascending order
    real(dp), intent(out) :: probability(:) !< empirical CDF in the original packed order
    integer :: i, n
#ifdef MHM_WITH_MPI
    integer :: p, j, ierr, lower, nr
    integer, allocatable :: send_count(:), recv_count(:), send_disp(:), recv_disp(:), order(:)
    integer(i8) :: offset, total
    real(dp), allocatable :: sorted(:), samples(:), pool(:), received(:), cdf(:)
    real(dp) :: next(2), split
#endif
    n = size(values)
    if (self%workers == 1) then
      probability(permutation(n)) = real(n,dp)/real(n+1,dp)
      do i=n-1,1,-1
        probability(permutation(i)) = real(i,dp)/real(n+1,dp)
        if (eq(values(permutation(i)),values(permutation(i+1)))) &
          probability(permutation(i)) = probability(permutation(i+1))
      end do
      return
    end if
#ifdef MHM_WITH_MPI
    p = self%workers
    sorted = values(permutation)
    allocate(samples(p-1),pool(p*(p-1)),send_count(p),recv_count(p),send_disp(p),recv_disp(p))
    do i=1,p-1
      samples(i) = sorted(max(1,i*n/p))
    end do
    call MPI_Allgather(samples,p-1,MPI_DOUBLE_PRECISION,pool,p-1,MPI_DOUBLE_PRECISION,self%comm,ierr)
    order = sort_index(pool)
    lower = 1
    do j=1,p-1
      split = pool(order(j*p))
      send_disp(j) = lower-1
      do while (lower <= n)
        if (sorted(lower) > split) exit
        lower = lower+1
      end do
      send_count(j) = lower-1-send_disp(j)
    end do
    send_disp(p) = lower-1
    send_count(p) = n-lower+1
    call MPI_Alltoall(send_count,1,MPI_INTEGER,recv_count,1,MPI_INTEGER,self%comm,ierr)
    recv_disp(1) = 0
    do i=2,p
      recv_disp(i) = recv_disp(i-1)+recv_count(i-1)
    end do
    nr = sum(recv_count)
    allocate(received(nr),cdf(nr))
    call MPI_Alltoallv(sorted,send_count,send_disp,MPI_DOUBLE_PRECISION,received,recv_count,recv_disp, &
      MPI_DOUBLE_PRECISION,self%comm,ierr)
    call MPI_Exscan(int(nr,i8),offset,1,MPI_INTEGER8,MPI_SUM,self%comm,ierr)
    if (self%rank == 0) offset = 0
    call MPI_Allreduce(int(n,i8),total,1,MPI_INTEGER8,MPI_SUM,self%comm,ierr)
    if (nr > 0) order = sort_index(received)
    next = [0.0_dp,-1.0_dp]
    if (self%rank < p-1) call MPI_Recv(next,2,MPI_DOUBLE_PRECISION,self%rank+1,1,self%comm,MPI_STATUS_IGNORE,ierr)
    do i=nr,1,-1
      j = order(i)
      cdf(j) = real(offset+i,dp)/real(total+1_i8,dp)
      if (next(2) >= 0 .and. eq(received(j),next(1))) cdf(j) = next(2)
      next = [received(j),cdf(j)]
    end do
    if (self%rank > 0) call MPI_Send(next,2,MPI_DOUBLE_PRECISION,self%rank-1,1,self%comm,ierr)
    call MPI_Alltoallv(cdf,recv_count,recv_disp,MPI_DOUBLE_PRECISION,sorted,send_count,send_disp, &
      MPI_DOUBLE_PRECISION,self%comm,ierr)
    probability(permutation) = sorted
#endif
  end subroutine

  !> \brief Emit one complete line per rank. Reduction is performed by the benchmark runner.
  subroutine report(self)
    class(partition_t), intent(in) :: self !< domain partition
    integer(i8) :: now, rate
    if (.not.self%profile) return
    call system_clock(now,rate)
    write(*,'(a,i0,4(1x,es18.10))') "MHM_TIMING ",self%rank, &
      real([self%read_ticks,self%write_ticks,self%loop_ticks-self%start_ticks,now-self%start_ticks],dp)/real(rate,dp)
  end subroutine

  !> \brief Release the private communicator before MPI finalization.
  subroutine partition_destroy(self)
    class(partition_t), intent(inout) :: self !< domain partition
#ifdef MHM_WITH_MPI
    integer :: ierr
    if (self%workers > 1) call MPI_Comm_free(self%comm,ierr)
#endif
    if (allocated(self%first)) deallocate(self%first,self%count,self%extent,self%chunks)
    self%workers = 1
    self%rank = 0
    self%expected_cells = 0
  end subroutine
end module mo_domain_partition
