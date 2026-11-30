! =============================================================================
! cbed_domain.F90 - the block of the global (lon, lat) grid that this MPI rank runs.
!
! As MOM6/FMS: the grid is split into layout(1) x layout(2) blocks with FMS's even-split
! rule (mpp_compute_extent, copied below), blocks listed in an FMS mask table get no
! rank, and the remaining blocks are given to the ranks in order, i (lon) fastest.
! So a run with MOM6's LAYOUT and MASKTABLE has the same blocks on the same ranks.
!
! Mask table format (FMS): line 1 the number of masked blocks, line 2 "nx, ny",
! then one "i, j" per masked block (1-based block indices).
! =============================================================================
module cbed_domain
   use mpi
   use cbed_log, only: fatal
   implicit none
   private
   public :: domain_type, make_domain, compute_extent

   type domain_type
      integer :: rank = 0, nranks = 1
      integer :: nlon = 0, nlat = 0        ! global grid
      integer :: bi = 1, bj = 1            ! this rank's block in the layout (1-based)
      integer :: i0 = 1, i1 = 1            ! global lon indices of the block (1-based)
      integer :: j0 = 1, j1 = 1            ! global lat indices
      integer :: ni = 1, nj = 1            ! block size
   end type domain_type

contains

   subroutine make_domain(layout, mask_table, nlon, nlat, dom)
      integer, intent(in) :: layout(2), nlon, nlat
      character(len=*), intent(in) :: mask_table
      type(domain_type), intent(out) :: dom

      logical :: masked(layout(1), layout(2))
      integer :: ibegin(0:layout(1)-1), iend(0:layout(1)-1)
      integer :: jbegin(0:layout(2)-1), jend(0:layout(2)-1)
      integer :: bi, bj, n, ierr
      character(len=256) :: message

      call MPI_Comm_rank(MPI_COMM_WORLD, dom%rank, ierr)
      call MPI_Comm_size(MPI_COMM_WORLD, dom%nranks, ierr)
      dom%nlon = nlon
      dom%nlat = nlat
      if (layout(1) > nlon .or. layout(2) > nlat) &
         call fatal('layout is larger than the grid')

      masked = .false.
      if (len_trim(mask_table) > 0) call read_mask_table(mask_table, layout, masked)
      if (dom%nranks /= count(.not. masked)) then
         write(message, '(a,i0,a,i0,a,i0,a,i0,a,i0,a)') 'running on ', dom%nranks, &
            ' ranks, but layout ', layout(1), ' x ', layout(2), ' less ', count(masked), &
            ' masked blocks needs ', count(.not. masked), ' ranks'
         call fatal(message)
      endif

      call compute_extent(1, nlon, layout(1), ibegin, iend)
      call compute_extent(1, nlat, layout(2), jbegin, jend)

      n = -1
      do bj = 1, layout(2)
         do bi = 1, layout(1)
            if (masked(bi, bj)) cycle
            n = n + 1
            if (n == dom%rank) then
               dom%bi = bi
               dom%bj = bj
               dom%i0 = ibegin(bi-1)
               dom%i1 = iend(bi-1)
               dom%j0 = jbegin(bj-1)
               dom%j1 = jend(bj-1)
            endif
         enddo
      enddo
      dom%ni = dom%i1 - dom%i0 + 1
      dom%nj = dom%j1 - dom%j0 + 1
   end subroutine make_domain

   subroutine read_mask_table(path, layout, masked)
      character(len=*), intent(in) :: path
      integer, intent(in) :: layout(2)
      logical, intent(out) :: masked(layout(1), layout(2))
      integer :: unit, ios, n, k, nx, ny, bi, bj

      masked = .false.
      open(newunit=unit, file=path, status='old', action='read', iostat=ios)
      if (ios /= 0) call fatal('cannot open the mask table '//trim(path))
      read(unit, *, iostat=ios) n
      if (ios == 0) read(unit, *, iostat=ios) nx, ny
      if (ios /= 0) call fatal('cannot read the mask table '//trim(path))
      if (nx /= layout(1) .or. ny /= layout(2)) &
         call fatal('the mask table '//trim(path)//' is for another layout')
      do k = 1, n
         read(unit, *, iostat=ios) bi, bj
         if (ios /= 0) call fatal('the mask table '//trim(path)//' is shorter than its count')
         if (bi < 1 .or. bi > nx .or. bj < 1 .or. bj > ny) &
            call fatal('the mask table '//trim(path)//' has a block outside the layout')
         masked(bi, bj) = .true.
      enddo
      close(unit)
   end subroutine read_mask_table

   ! FMS mpp_domains_define.inc: mpp_compute_extent, without the "extent" option
   subroutine compute_extent(isg, ieg, ndivs, ibegin, iend)
      integer, intent(in) :: isg, ieg, ndivs
      integer, dimension(0:), intent(out) :: ibegin, iend

      integer :: ndiv, imax, ndmax, ndmirror, is, ie
      logical :: symmetrize

      is = isg
      do ndiv = 0, ndivs-1
         symmetrize = ( even(ndivs) .and. even(ieg-isg+1) ) .or. &
                      ( odd(ndivs) .and. odd(ieg-isg+1) ) .or. &
                      ( odd(ndivs) .and. even(ieg-isg+1) .and. ndivs < (ieg-isg+1)/2 )
         if (ndiv == 0) then
            imax = ieg
            ndmax = ndivs
         end if
         if (ndiv < (ndivs-1)/2+1) then
            ie = is + ceiling( real(imax-is+1)/(ndmax-ndiv) ) - 1
            ndmirror = (ndivs-1) - ndiv
            if (ndmirror > ndiv .and. symmetrize) then
               ibegin(ndmirror) = max( isg+ieg-ie, ie+1 )
               iend(ndmirror) = max( isg+ieg-is, ie+1 )
               imax = ibegin(ndmirror) - 1
               ndmax = ndmax - 1
            end if
         else
            if (symmetrize) then
               is = ibegin(ndiv)
               ie = iend(ndiv)
            else
               ie = is + ceiling( real(imax-is+1)/(ndmax-ndiv) ) - 1
            end if
         end if
         ibegin(ndiv) = is
         iend(ndiv) = ie
         if (ie < is) call fatal('compute_extent: a block would be empty')
         if (ndiv == ndivs-1 .and. iend(ndiv) /= ieg) &
            call fatal('compute_extent: the blocks do not cover the grid')
         is = ie + 1
      end do
   contains
      logical function even(n)
         integer, intent(in) :: n
         even = mod(n, 2) == 0
      end function even
      logical function odd(n)
         integer, intent(in) :: n
         odd = mod(n, 2) == 1
      end function odd
   end subroutine compute_extent

end module cbed_domain
