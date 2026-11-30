! =============================================================================
! cbed_netcdf.F90 - reading this rank's block from the input files (netcdf-fortran).
!
! The files are written by prepare.py. A variable that Python sees as (time, lat, lon)
! is (lon, lat, time) here; (lev, y, x) is (x, y, lev). Every rank opens the input files
! itself (read-only) and reads only its block.
! =============================================================================
module cbed_netcdf
   use netcdf
   use cbed_log, only: fatal
   use cbed_domain, only: domain_type
   implicit none
   private
   public :: check, open_input, dim_length, var_id, read_axis, read_global_att
   public :: read_block, read_block_levels, read_record

contains

   subroutine check(status, context)
      integer, intent(in) :: status
      character(len=*), intent(in) :: context
      if (status /= NF90_NOERR) call fatal(trim(context)//': '//trim(nf90_strerror(status)))
   end subroutine check

   integer function open_input(path) result(ncid)
      character(len=*), intent(in) :: path
      call check(nf90_open(path, NF90_NOWRITE, ncid), 'open '//trim(path))
   end function open_input

   integer function dim_length(ncid, name, path) result(n)
      integer, intent(in) :: ncid
      character(len=*), intent(in) :: name, path
      integer :: dimid
      call check(nf90_inq_dimid(ncid, name, dimid), trim(path)//': dimension '//name)
      call check(nf90_inquire_dimension(ncid, dimid, len=n), trim(path)//': dimension '//name)
   end function dim_length

   integer function var_id(ncid, name, path) result(varid)
      integer, intent(in) :: ncid
      character(len=*), intent(in) :: name, path
      call check(nf90_inq_varid(ncid, name, varid), trim(path)//': variable '//name)
   end function var_id

   ! a whole 1-D variable (e.g. the time axis)
   subroutine read_axis(ncid, name, path, values)
      integer, intent(in) :: ncid
      character(len=*), intent(in) :: name, path
      real, allocatable, intent(out) :: values(:)
      integer :: varid, dimids(1), n
      varid = var_id(ncid, name, path)
      call check(nf90_inquire_variable(ncid, varid, dimids=dimids), trim(path)//': '//name)
      call check(nf90_inquire_dimension(ncid, dimids(1), len=n), trim(path)//': '//name)
      allocate(values(n))
      call check(nf90_get_var(ncid, varid, values), trim(path)//': read '//name)
   end subroutine read_axis

   real function read_global_att(ncid, name, path) result(value)
      integer, intent(in) :: ncid
      character(len=*), intent(in) :: name, path
      call check(nf90_get_att(ncid, NF90_GLOBAL, name, value), trim(path)//': attribute '//name)
   end function read_global_att

   ! a (lat, lon) variable, this rank's block
   subroutine read_block(ncid, name, path, dom, values)
      integer, intent(in) :: ncid
      character(len=*), intent(in) :: name, path
      type(domain_type), intent(in) :: dom
      real, intent(out) :: values(dom%ni, dom%nj)
      call check(nf90_get_var(ncid, var_id(ncid, name, path), values, &
                              start=(/ dom%i0, dom%j0 /), count=(/ dom%ni, dom%nj /)), &
                 trim(path)//': read '//name)
   end subroutine read_block

   ! a (lev, y, x) variable, this rank's block, all levels
   subroutine read_block_levels(ncid, name, path, dom, nlev, values)
      integer, intent(in) :: ncid, nlev
      character(len=*), intent(in) :: name, path
      type(domain_type), intent(in) :: dom
      real, intent(out) :: values(dom%ni, dom%nj, nlev)
      call check(nf90_get_var(ncid, var_id(ncid, name, path), values, &
                              start=(/ dom%i0, dom%j0, 1 /), count=(/ dom%ni, dom%nj, nlev /)), &
                 trim(path)//': read '//name)
   end subroutine read_block_levels

   ! record k of a (time, lat, lon) variable, this rank's block
   subroutine read_record(ncid, varid, k, dom, values)
      integer, intent(in) :: ncid, varid, k
      type(domain_type), intent(in) :: dom
      real, intent(out) :: values(dom%ni, dom%nj)
      call check(nf90_get_var(ncid, varid, values, start=(/ dom%i0, dom%j0, k /), &
                              count=(/ dom%ni, dom%nj, 1 /)), 'read a forcing record')
   end subroutine read_record

end module cbed_netcdf
