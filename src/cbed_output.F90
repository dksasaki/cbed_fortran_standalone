! =============================================================================
! cbed_output.F90 - the output file (block means) and the restart, written by all
! ranks into one file each (parallel netCDF-4, collective writes of the blocks).
!
! Output: the selected fields among the 9 states (time, layer, lat, lon) [mol m-3] and
! the 10 fluxes (time, lat, lon); 1e20 (_FillValue) on land and in masked blocks. Chunks
! are one map (one time, one layer), so a map reads one chunk.
! Restart: the layout of MOM6's generic_CBED.res.nc: cbed_om1 ... cbed_talk (lev, y, x)
! and the six cbed_b_*_acc (y, x), 0 where no rank wrote; gathered on rank 0 and written
! by it.
! =============================================================================
module cbed_output
   use mpi
   use netcdf
   use cbed_log, only: fatal
   use cbed_domain, only: domain_type
   use cbed_netcdf, only: check
   implicit none
   private
   public :: NSTATES, NFLUXES, STATE_NAMES, FLUX_NAMES, output_type, create_output, &
             write_record, close_output, write_restart

   integer, parameter :: NSTATES = 9, NFLUXES = 10, NFIELDS = NSTATES + NFLUXES
   real, parameter :: FILL = 1.0e20
   character(len=16), parameter :: STATE_NAMES(NSTATES) = (/ character(len=16) :: &
      'OM1', 'OM2', 'OM3', 'O2', 'NH4', 'NO3', 'ODU', 'DIC', 'TAlk' /)
   character(len=16), parameter :: RESTART_NAMES(NSTATES) = (/ character(len=16) :: &
      'cbed_om1', 'cbed_om2', 'cbed_om3', 'cbed_o2', 'cbed_nh4', 'cbed_no3', 'cbed_odu', &
      'cbed_dic', 'cbed_talk' /)
   character(len=24), parameter :: ACC_NAMES(6) = (/ character(len=24) :: &
      'cbed_b_o2_acc', 'cbed_b_dic_acc', 'cbed_b_nh4_acc', 'cbed_b_no3_acc', &
      'cbed_b_alk_org_acc', 'cbed_b_odu_acc' /)
   character(len=16), parameter :: FLUX_NAMES(NFLUXES) = (/ character(len=16) :: &
      'o2_flux', 'nh4_flux', 'no3_flux', 'dic_flux', 'talk_flux', 'odu_flux', &
      'burial_om', 'denit', 'remin', 'w' /)
   character(len=16), parameter :: FLUX_UNITS(NFLUXES) = (/ character(len=16) :: &
      'mol m-2 s-1', 'mol m-2 s-1', 'mol m-2 s-1', 'mol m-2 s-1', 'eq m-2 s-1', &
      'mol m-2 s-1', 'mol m-2 s-1', 'mol m-2 s-1', 'mol C m-2 s-1', 'm s-1' /)
   character(len=40), parameter :: FLUX_LONG(NFLUXES) = (/ character(len=40) :: &
      'O2 flux', 'NH4 flux', 'NO3 flux', 'DIC flux', 'alkalinity flux', 'ODU flux', &
      'organic matter burial', 'denitrification', 'remineralisation, sum(R_dic svf dz)', &
      'burial velocity at the top layer' /)

   type output_type
      integer :: ncid = -1
      integer :: varid(NFIELDS) = 0      ! 0: not written
   end type output_type

contains

   subroutine create_output(path, fields, deflate, dom, days, start_date, calendar, &
                            lon, lat, dz, z_mid, out)
      character(len=*), intent(in) :: path, fields(:), start_date, calendar
      integer, intent(in) :: deflate
      type(domain_type), intent(in) :: dom
      real, intent(in) :: days(:), lon(:), lat(:), dz(:), z_mid(:)
      type(output_type), intent(out) :: out

      integer :: ncid, d_time, d_layer, d_lat, d_lon, v, f, k, nk, varid
      logical :: wanted(NFIELDS)
      character(len=16) :: name

      nk = size(dz)
      wanted = .false.
      do f = 1, size(fields)
         if (len_trim(fields(f)) == 0) cycle
         k = findloc([STATE_NAMES, FLUX_NAMES], trim(fields(f)), dim=1)
         if (k == 0) call fatal('unknown output field '//trim(fields(f))// &
                                ' (see the list in cbed.nml)')
         wanted(k) = .true.
      enddo

      call check(nf90_create(path, ior(NF90_NETCDF4, NF90_CLOBBER), ncid, &
                             comm=MPI_COMM_WORLD, info=MPI_INFO_NULL), 'create '//trim(path))
      out%ncid = ncid
      call check(nf90_put_att(ncid, NF90_GLOBAL, 'title', &
                              'CBED (generic_CBED.F90) run by cbed_standalone'), path)
      call check(nf90_def_dim(ncid, 'time', size(days), d_time), path)
      call check(nf90_def_dim(ncid, 'layer', nk, d_layer), path)
      call check(nf90_def_dim(ncid, 'lat', dom%nlat, d_lat), path)
      call check(nf90_def_dim(ncid, 'lon', dom%nlon, d_lon), path)
      call def_axis('time', d_time, 'days since '//trim(start_date), 'middle of the averaging block')
      call check(nf90_put_att(ncid, varid, 'calendar', trim(calendar)), path)
      call def_axis('layer', d_layer, '1', 'CBED layer')
      call def_axis('lat', d_lat, 'degrees_north', 'latitude')
      call def_axis('lon', d_lon, 'degrees_east', 'longitude')
      call def_axis('dz', d_layer, 'm', 'layer thickness')
      call def_axis('z', d_layer, 'm', 'layer mid-depth')

      do v = 1, NFIELDS
         if (.not. wanted(v)) cycle
         if (v <= NSTATES) then
            name = STATE_NAMES(v)
            call check(nf90_def_var(ncid, trim(name), NF90_DOUBLE, &
                                    (/ d_lon, d_lat, d_layer, d_time /), varid, &
                                    chunksizes=(/ dom%nlon, dom%nlat, 1, 1 /)), path)
            call check(nf90_put_att(ncid, varid, 'units', 'mol m-3'), path)
            call check(nf90_put_att(ncid, varid, 'long_name', 'CBED '//trim(name)), path)
         else
            name = FLUX_NAMES(v - NSTATES)
            call check(nf90_def_var(ncid, trim(name), NF90_DOUBLE, (/ d_lon, d_lat, d_time /), &
                                    varid, chunksizes=(/ dom%nlon, dom%nlat, 1 /)), path)
            call check(nf90_put_att(ncid, varid, 'units', trim(FLUX_UNITS(v - NSTATES))), path)
            call check(nf90_put_att(ncid, varid, 'long_name', trim(FLUX_LONG(v - NSTATES))), path)
         endif
         if (deflate > 0) &
            call check(nf90_def_var_deflate(ncid, varid, 1, 1, deflate), trim(path)//' deflate')
         call check(nf90_def_var_fill(ncid, varid, 0, FILL), path)
         call check(nf90_put_att(ncid, varid, 'missing_value', FILL), path)
         out%varid(v) = varid
      enddo
      call check(nf90_enddef(ncid), path)

      ! the axes: written by rank 0 alone
      call put_axis('time', days)
      call put_axis('layer', real((/ (k, k = 1, nk) /)))
      call put_axis('lat', lat)
      call put_axis('lon', lon)
      call put_axis('dz', dz)
      call put_axis('z', z_mid)
      do v = 1, NFIELDS
         if (out%varid(v) > 0) &
            call check(nf90_var_par_access(ncid, out%varid(v), NF90_COLLECTIVE), path)
      enddo

   contains

      subroutine def_axis(axis, dimid, units, long_name)
         character(len=*), intent(in) :: axis, units, long_name
         integer, intent(in) :: dimid
         call check(nf90_def_var(ncid, axis, NF90_DOUBLE, (/ dimid /), varid), path)
         call check(nf90_put_att(ncid, varid, 'units', units), path)
         call check(nf90_put_att(ncid, varid, 'long_name', long_name), path)
      end subroutine def_axis

      subroutine put_axis(axis, values)
         character(len=*), intent(in) :: axis
         real, intent(in) :: values(:)
         integer :: axis_id
         call check(nf90_inq_varid(ncid, axis, axis_id), path)
         call check(nf90_var_par_access(ncid, axis_id, NF90_INDEPENDENT), path)
         if (dom%rank == 0) call check(nf90_put_var(ncid, axis_id, values), trim(path)//' '//axis)
      end subroutine put_axis

   end subroutine create_output

   ! one output record: states (ni, nj, nk, NSTATES) and fluxes (ni, nj, NFLUXES) of this
   ! rank's block, FILL already set on land
   subroutine write_record(out, rec, dom, states, fluxes)
      type(output_type), intent(in) :: out
      integer, intent(in) :: rec
      type(domain_type), intent(in) :: dom
      real, intent(in) :: states(:, :, :, :), fluxes(:, :, :)
      integer :: v, nk
      nk = size(states, 3)
      do v = 1, NSTATES
         if (out%varid(v) == 0) cycle
         call check(nf90_put_var(out%ncid, out%varid(v), states(:, :, :, v), &
                                 start=(/ dom%i0, dom%j0, 1, rec /), &
                                 count=(/ dom%ni, dom%nj, nk, 1 /)), 'write '//STATE_NAMES(v))
      enddo
      do v = 1, NFLUXES
         if (out%varid(NSTATES + v) == 0) cycle
         call check(nf90_put_var(out%ncid, out%varid(NSTATES + v), fluxes(:, :, v), &
                                 start=(/ dom%i0, dom%j0, rec /), &
                                 count=(/ dom%ni, dom%nj, 1 /)), 'write '//FLUX_NAMES(v))
      enddo
   end subroutine write_record

   subroutine close_output(out)
      type(output_type), intent(inout) :: out
      call check(nf90_close(out%ncid), 'close the output file')
   end subroutine close_output

   ! the final state (ni, nj, nk, NSTATES) and acc (ni, nj, 6) in generic_CBED.res.nc layout.
   ! The blocks are gathered on rank 0, which writes each variable whole (one contiguous
   ! write): much faster than every rank writing its block as many small strips.
   subroutine write_restart(path, dom, state, acc)
      character(len=*), intent(in) :: path
      type(domain_type), intent(in) :: dom
      real, intent(in) :: state(:, :, :, :), acc(:, :, :)
      integer :: ncid, d_x, d_y, d_lev, v, k, nk, varid(NSTATES + 6), x_id, y_id, ierr
      integer :: boxes(4, dom%nranks)
      real, allocatable :: field(:, :, :)

      nk = size(state, 3)
      call MPI_Gather((/ dom%i0, dom%i1, dom%j0, dom%j1 /), 4, MPI_INTEGER, boxes, 4, &
                      MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
      if (dom%rank == 0) then
         allocate(field(dom%nlon, dom%nlat, nk))
         call check(nf90_create(path, ior(NF90_NETCDF4, NF90_CLOBBER), ncid), 'create '//trim(path))
         call check(nf90_def_dim(ncid, 'x', dom%nlon, d_x), path)
         call check(nf90_def_dim(ncid, 'y', dom%nlat, d_y), path)
         call check(nf90_def_dim(ncid, 'lev', nk, d_lev), path)
         call check(nf90_def_var(ncid, 'x', NF90_DOUBLE, (/ d_x /), x_id), path)
         call check(nf90_def_var(ncid, 'y', NF90_DOUBLE, (/ d_y /), y_id), path)
         do v = 1, NSTATES
            call check(nf90_def_var(ncid, trim(RESTART_NAMES(v)), NF90_DOUBLE, &
                                    (/ d_x, d_y, d_lev /), varid(v)), path)
         enddo
         do v = 1, 6
            call check(nf90_def_var(ncid, trim(ACC_NAMES(v)), NF90_DOUBLE, (/ d_x, d_y /), &
                                    varid(NSTATES + v)), path)
         enddo
         call check(nf90_enddef(ncid), path)
         call check(nf90_put_var(ncid, x_id, real((/ (k, k = 1, dom%nlon) /))), path)
         call check(nf90_put_var(ncid, y_id, real((/ (k, k = 1, dom%nlat) /))), path)
      else
         allocate(field(1, 1, nk))
      endif

      do v = 1, NSTATES
         call gather_field(state(:, :, :, v), nk)
         if (dom%rank == 0) call check(nf90_put_var(ncid, varid(v), field), &
                                       'write '//RESTART_NAMES(v))
      enddo
      do v = 1, 6
         call gather_field(acc(:, :, v:v), 1)
         if (dom%rank == 0) call check(nf90_put_var(ncid, varid(NSTATES + v), field(:, :, 1)), &
                                       'write '//ACC_NAMES(v))
      enddo
      if (dom%rank == 0) call check(nf90_close(ncid), 'close '//trim(path))

   contains

      ! every rank's block of one variable into field (rank 0); 0 where no rank wrote
      subroutine gather_field(local, nlev)
         real, intent(in) :: local(:, :, :)
         integer, intent(in) :: nlev
         integer :: counts(dom%nranks), displs(dom%nranks), r, ni_r, nj_r
         real, allocatable :: buffer(:)

         do r = 1, dom%nranks
            counts(r) = (boxes(2, r) - boxes(1, r) + 1) * (boxes(4, r) - boxes(3, r) + 1) * nlev
         enddo
         displs(1) = 0
         do r = 2, dom%nranks
            displs(r) = displs(r - 1) + counts(r - 1)
         enddo
         if (dom%rank == 0) then
            allocate(buffer(sum(counts)))
         else
            allocate(buffer(1))
         endif
         call MPI_Gatherv(reshape(local(:, :, 1:nlev), (/ size(local(:, :, 1:nlev)) /)), &
                          size(local(:, :, 1:nlev)), MPI_DOUBLE_PRECISION, buffer, counts, &
                          displs, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
         if (dom%rank /= 0) return
         field = 0.0
         do r = 1, dom%nranks
            ni_r = boxes(2, r) - boxes(1, r) + 1
            nj_r = boxes(4, r) - boxes(3, r) + 1
            field(boxes(1, r):boxes(2, r), boxes(3, r):boxes(4, r), 1:nlev) = &
               reshape(buffer(displs(r) + 1:displs(r) + counts(r)), (/ ni_r, nj_r, nlev /))
         enddo
      end subroutine gather_field

   end subroutine write_restart

end module cbed_output
