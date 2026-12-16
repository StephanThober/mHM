!> \brief Compare distributed empirical ranks against a hand-counted tied distribution.
program test_mpi_slope
  use mpi_f08
  use mo_domain_partition, only: partition_t
  use mo_kind, only: dp, i4
  implicit none
  type(partition_t) :: domain
  integer(i4) :: ierr, n
  real(dp) :: slope(3), probability(3), expected(3)
  call MPI_Init(ierr)
  call domain%init()
  n = domain%workers
  ! Each rank contributes one distinct low slope and two equal high slopes.
  slope = [100._dp, real(domain%rank,dp), 100._dp]
  call domain%empirical_ranks(slope,[2,1,3],probability)
  expected = real([3*n,domain%rank+1,3*n],dp)/real(3*n+1,dp)
  if (any(abs(probability-expected) > epsilon(1._dp))) call MPI_Abort(domain%comm,1,ierr)
  call domain%destroy()
  call MPI_Finalize(ierr)
end program test_mpi_slope
