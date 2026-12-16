!> \brief Check coverage for a sparse, non-square grid and odd rank counts.
program test_domain_partition
  use mo_domain_partition, only: split_tiles
  use mo_kind, only: i4
  implicit none
  integer(i4) :: cells(5,3), owners(5,3), first(2), last(2), rank, workers
  cells = reshape([0,0,4,0,0, 0,7,3,1,0, 0,1,0,0,5],shape(cells))
  do workers=1,4
    owners = 0
    do rank=0,workers-1
      call split_tiles(cells,workers,rank,first,last)
      associate (tiles => owners(first(1):last(1),first(2):last(2)))
        tiles = tiles + 1
      end associate
      if (sum(cells(first(1):last(1),first(2):last(2))) <= 0) error stop "Empty partition"
    end do
    if (any(owners /= 1)) error stop "Lost or shared tile"
  end do
end program test_domain_partition
