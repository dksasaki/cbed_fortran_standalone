! =============================================================================
! cbed_log.F90 - messages: say() prints on rank 0, fatal() prints and stops all ranks.
! =============================================================================
module cbed_log
   use mpi
   implicit none
   private
   public :: say, fatal

contains

   subroutine say(message)
      character(len=*), intent(in) :: message
      integer :: rank, ierr
      call MPI_Comm_rank(MPI_COMM_WORLD, rank, ierr)
      if (rank == 0) then
         write(*, '(a)') trim(message)
         flush(6)
      endif
   end subroutine say

   subroutine fatal(message)
      character(len=*), intent(in) :: message
      integer :: rank, ierr
      call MPI_Comm_rank(MPI_COMM_WORLD, rank, ierr)
      write(*, '(a,i0,a)') 'cbed_standalone (rank ', rank, '): '//trim(message)
      flush(6)
      call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
   end subroutine fatal

end module cbed_log
