! =============================================================================
! cbed_standalone.F90 - the model's sediment module (generic_CBED.F90, unchanged) on a
! grid, forced by bottom-water fields, in parallel with MPI.
!
!     mpirun -n N cbed_standalone [NAMELIST]     (in a run directory; default cbed.nml)
!
! Each rank runs one block of the grid (cbed_domain), as MOM6 does. Each step does what
! MOM6 does each tracer step for the bottom cell: set the COBALT bottom fields, then
! call generic_CBED_update_from_source for the whole block (land is skipped through
! grid_kmt = 0). The forcing is interpolated in time to the middle of each step
! (cbed_forcing). Every output_every steps the means are written (cbed_output); at the
! end the restart.
! =============================================================================
program cbed_standalone
   use mpi
   use netcdf, only: nf90_close
   use cbed_log, only: say, fatal
   use cbed_config, only: config_type, read_config
   use cbed_domain, only: domain_type, make_domain
   use cbed_netcdf, only: open_input, dim_length, read_axis, read_block, read_block_levels, check
   use cbed_forcing, only: NFORCING, forcing_type, open_forcing, forcing_values, check_span, &
                           close_forcing, F_FNTOT, F_O2, F_NO3, F_DIC, F_ALK, F_NH4, F_TEMP, &
                           F_ARAG, F_CALC, F_SITOT, F_LITH, F_FETOT, F_PTOT
   use cbed_output, only: NSTATES, NFLUXES, RESTART_NAMES, ACC_NAMES, output_type, &
                          create_output, write_record, close_output, write_restart
   use cobalt_types, only: generic_COBALT_type, phytoplankton, NUM_PHYTO
   use time_manager_mod, only: time_type
   use g_tracer_utils, only: g_tracer_type
   use data_override_mod, only: por_field
   use mpp_mod, only: null_unit, null_open
   use generic_CBED, only: generic_CBED_init, generic_CBED_update_from_source, cbed, &
                           nk_cbed, dz_cbed, z_cbed_mid, svf, w
   implicit none

   integer, parameter :: NK = 1                  ! one water level: the bottom cell
   real, parameter :: FILL = 1.0e20
   type(config_type) :: cfg
   type(domain_type) :: dom
   type(forcing_type) :: forcing
   type(output_type) :: out
   type(generic_COBALT_type) :: cob
   type(phytoplankton) :: phyto(NUM_PHYTO)
   type(g_tracer_type), pointer :: tracer_list => null()
   type(time_type) :: model_time

   real, allocatable :: depth(:,:), porosity(:,:), mask(:,:), lon(:), lat(:), days(:)
   real, allocatable :: forc(:,:,:), state_sum(:,:,:,:), flux_sum(:,:,:)
   real, allocatable :: states(:,:,:,:), fluxes(:,:,:), acc(:,:,:)
   real, allocatable :: grid_tmask(:,:,:), rho_dzt(:,:,:), dzt(:,:,:)
   integer, allocatable :: grid_kmt(:,:), mask_coast(:,:)
   integer :: ierr, ncid, it, rec, nout, n_in_record, ni, nj, k, n_wet, n_wet_all
   real :: t, wall0
   character(len=256) :: message, nml_path

   call MPI_Init(ierr)
   wall0 = MPI_Wtime()
   nml_path = 'cbed.nml'
   if (command_argument_count() >= 1) call get_command_argument(1, nml_path)
   call read_config(nml_path, cfg)

   ! the grid, this rank's block, and its static fields
   ncid = open_input(cfg%static_file)
   call make_domain(cfg%layout, cfg%mask_table, dim_length(ncid, 'lon', cfg%static_file), &
                    dim_length(ncid, 'lat', cfg%static_file), dom)
   ni = dom%ni
   nj = dom%nj
   allocate(depth(ni, nj), porosity(ni, nj), mask(ni, nj))
   call read_block(ncid, 'depth', cfg%static_file, dom, depth)
   call read_block(ncid, 'porosity', cfg%static_file, dom, porosity)
   call read_block(ncid, 'mask', cfg%static_file, dom, mask)
   call read_axis(ncid, 'lon', cfg%static_file, lon)
   call read_axis(ncid, 'lat', cfg%static_file, lat)
   call check(nf90_close(ncid), cfg%static_file)
   n_wet = count(mask > 0.5)
   call MPI_Reduce(n_wet, n_wet_all, 1, MPI_INTEGER, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
   write(message, '(a,i0,a,i0,a,i0,a,i0,a,i0,a)') 'cbed_standalone: grid ', dom%nlon, ' x ', &
      dom%nlat, ', ', dom%nranks, ' ranks (layout ', cfg%layout(1), ' x ', cfg%layout(2), &
      ')'
   call say(message)
   write(message, '(a,i0,a,i0,a,f0.1,a)') '   ', n_wet_all, ' columns, ', cfg%nsteps, &
      ' steps of ', cfg%dt, ' s from '//trim(cfg%start_date)//' ('//trim(nml_path)//')'
   call say(message)

   ! CBED on the block (local indices 1..ni, 1..nj, as the model's compute domain)
   allocate(grid_kmt(ni, nj), mask_coast(ni, nj), grid_tmask(ni, nj, NK))
   allocate(rho_dzt(ni, nj, NK), dzt(ni, nj, NK))
   grid_kmt = merge(1, 0, mask > 0.5)
   grid_tmask(:, :, 1) = merge(1.0, 0.0, mask > 0.5)
   mask_coast = 0
   rho_dzt = 1035.0
   dzt = 1.0
   call allocate_cobalt()
   call generic_CBED_init(cob, 1, ni, 1, nj, 1, ni, 1, nj, NK)
   cob%Rho_0 = cfg%rho0
   cob%zt(:, :, 1) = depth                       ! sets f.OM1-3 (depth of the bottom cell)
   cob%btm_omega_calc = 1.0
   allocate(por_field(ni, nj))
   por_field = porosity                          ! returned by data_override('OCN','por',...)
   cbed%do_adaptive_time_stepping = cfg%adaptive
   call read_initial_state()

   ! forcing and output
   call open_forcing(cfg%forcing_files(1:cfg%n_forcing), cfg%periodic, dom, forcing)
   call check_span(forcing, cfg%start_time + 0.5 * cfg%dt, &
                   cfg%start_time + (cfg%nsteps - 0.5) * cfg%dt)
   nout = (cfg%nsteps + cfg%output_every - 1) / cfg%output_every
   allocate(days(nout))
   do rec = 1, nout
      days(rec) = 0.5 * ((rec - 1) * cfg%output_every + min(rec * cfg%output_every, cfg%nsteps)) &
                  * cfg%dt / 86400.0
   enddo
   call create_output(cfg%output_file, cfg%output_fields(1:cfg%n_fields), cfg%deflate_level, &
                      dom, days, cfg%start_date, cfg%calendar, lon, lat, dz_cbed, z_cbed_mid, out)

   allocate(forc(ni, nj, NFORCING), state_sum(ni, nj, nk_cbed, NSTATES), flux_sum(ni, nj, NFLUXES))
   allocate(states(ni, nj, nk_cbed, NSTATES), fluxes(ni, nj, NFLUXES), acc(ni, nj, 6))
   state_sum = 0.0
   flux_sum = 0.0
   n_in_record = 0
   rec = 0

   ! the run
   do it = 1, cfg%nsteps
      t = cfg%start_time + (it - 0.5) * cfg%dt   ! middle of the step [s since the origin]
      call forcing_values(forcing, t, dom, forc)
      call set_bottom_fields()
      call generic_CBED_update_from_source(tracer_list, cob, phyto, 1, 1, mask_coast, &
           grid_tmask, grid_kmt, 1, ni, 1, nj, 1, ni, 1, nj, NK, 1.0 / cfg%dt, cfg%dt, 1, &
           model_time, rho_dzt, dzt)
      if (null_open) rewind(null_unit)          ! discard CBED's checksum lines

      call get_state(states)
      call get_fluxes(fluxes)
      state_sum = state_sum + states
      flux_sum = flux_sum + fluxes
      n_in_record = n_in_record + 1
      if (n_in_record == cfg%output_every .or. it == cfg%nsteps) then
         rec = rec + 1
         states = state_sum / n_in_record
         fluxes = flux_sum / n_in_record
         call land_to_fill()
         call write_record(out, rec, dom, states, fluxes)
         state_sum = 0.0
         flux_sum = 0.0
         n_in_record = 0
         if (mod(rec, max(1, nout / 10)) == 0 .or. rec == nout) then
            write(message, '(a,i0,a,i0,a,f0.1,a)') '   output record ', rec, ' of ', nout, &
               ' (', MPI_Wtime() - wall0, ' s)'
            call say(message)
         endif
      endif
   enddo

   call close_output(out, dom)
   call close_forcing(forcing)
   call get_state(states)
   call get_acc(acc)
   call write_restart(cfg%restart_file, dom, states, acc)
   write(message, '(a,f0.1,a)') 'cbed_standalone: done in ', MPI_Wtime() - wall0, ' s; wrote '// &
      trim(cfg%output_file)//' and '//trim(cfg%restart_file)
   call say(message)
   call MPI_Finalize(ierr)

contains

   ! the COBALT fields of the block that generic_CBED.F90 reads or writes
   subroutine allocate_cobalt()
      integer :: n
      call alloc2(cob%b_alk); call alloc2(cob%b_dic); call alloc2(cob%b_fed)
      call alloc2(cob%b_nh4); call alloc2(cob%b_no3); call alloc2(cob%b_o2)
      call alloc2(cob%b_po4); call alloc2(cob%b_sio4)
      call alloc2(cob%btm_alk); call alloc2(cob%btm_dic); call alloc2(cob%btm_no3)
      call alloc2(cob%btm_o2); call alloc2(cob%btm_omega_calc); call alloc2(cob%btm_temp)
      call alloc2(cob%cased_redis_coef); call alloc2(cob%cased_redis_delz)
      call alloc2(cob%fcased_burial); call alloc2(cob%fcased_redis)
      call alloc2(cob%fcased_redis_surfresp); call alloc2(cob%ffe_geotherm)
      call alloc2(cob%ffe_sed); call alloc2(cob%ffetot_btm); call alloc2(cob%fn_burial)
      call alloc2(cob%fno3denit_sed); call alloc2(cob%fnoxic_sed); call alloc2(cob%fnso4red_sed)
      call alloc2(cob%fntot_btm); call alloc2(cob%fp_burial); call alloc2(cob%fptot_btm)
      call alloc2(cob%frac_burial); call alloc2(cob%fsitot_btm); call alloc2(cob%n_det_override)
      call alloc2(cob%rho_dzt_bot)
      call alloc3(cob%f_cadet_arag_btf); call alloc3(cob%f_cadet_calc_btf); call alloc3(cob%f_cased)
      call alloc3(cob%f_lithdet_btf); call alloc3(cob%f_ndet); call alloc3(cob%f_ndet_btf)
      call alloc3(cob%f_nh4); call alloc3(cob%f_o2); call alloc3(cob%jfe_coast)
      call alloc3(cob%omega_calc); call alloc3(cob%zt)
      do n = 1, NUM_PHYTO
         call alloc3(phyto(n)%f_n); call alloc3(phyto(n)%vmove)
      enddo
   end subroutine allocate_cobalt

   subroutine alloc2(a)
      real, allocatable, intent(inout) :: a(:,:)
      allocate(a(ni, nj)); a = 0.0
   end subroutine alloc2

   subroutine alloc3(a)
      real, allocatable, intent(inout) :: a(:,:,:)
      allocate(a(ni, nj, NK)); a = 0.0
   end subroutine alloc3

   ! initial.nc (generic_CBED.res.nc layout) -> CBED's state and the acc fluxes
   subroutine read_initial_state()
      real :: s(ni, nj, nk_cbed, NSTATES), a(ni, nj, 6)
      integer :: nc, v
      nc = open_input(cfg%initial_file)
      if (dim_length(nc, 'lev', cfg%initial_file) /= nk_cbed) &
         call fatal(trim(cfg%initial_file)//': lev must have the CBED layers')
      do v = 1, NSTATES
         call read_block_levels(nc, trim(RESTART_NAMES(v)), cfg%initial_file, dom, nk_cbed, &
                                s(:, :, :, v))
      enddo
      do v = 1, 6
         call read_block(nc, trim(ACC_NAMES(v)), cfg%initial_file, dom, a(:, :, v))
      enddo
      call check(nf90_close(nc), cfg%initial_file)
      call put_state(s)
      call put_acc(a)
   end subroutine read_initial_state

   ! the COBALT bottom fields of this step, from the interpolated forcing
   subroutine set_bottom_fields()
      cob%fntot_btm = forc(:, :, F_FNTOT)
      cob%btm_o2 = forc(:, :, F_O2)
      cob%f_o2(:, :, 1) = forc(:, :, F_O2)
      cob%btm_no3 = forc(:, :, F_NO3)
      cob%btm_dic = forc(:, :, F_DIC)
      cob%btm_alk = forc(:, :, F_ALK)
      cob%f_nh4(:, :, 1) = forc(:, :, F_NH4)
      cob%btm_temp = forc(:, :, F_TEMP)
      cob%f_cadet_arag_btf(:, :, 1) = forc(:, :, F_ARAG)
      cob%f_cadet_calc_btf(:, :, 1) = forc(:, :, F_CALC)
      cob%fsitot_btm = forc(:, :, F_SITOT)
      cob%f_lithdet_btf(:, :, 1) = forc(:, :, F_LITH)
      cob%ffetot_btm = forc(:, :, F_FETOT)
      cob%fptot_btm = forc(:, :, F_PTOT)
   end subroutine set_bottom_fields

   ! CBED's state <-> s(ni, nj, nk_cbed, NSTATES), in the order of RESTART_NAMES
   subroutine get_state(s)
      real, intent(out) :: s(ni, nj, nk_cbed, NSTATES)
      s(:, :, :, 1) = cbed%f_om1(1:ni, 1:nj, :); s(:, :, :, 2) = cbed%f_om2(1:ni, 1:nj, :)
      s(:, :, :, 3) = cbed%f_om3(1:ni, 1:nj, :); s(:, :, :, 4) = cbed%f_o2(1:ni, 1:nj, :)
      s(:, :, :, 5) = cbed%f_nh4(1:ni, 1:nj, :); s(:, :, :, 6) = cbed%f_no3(1:ni, 1:nj, :)
      s(:, :, :, 7) = cbed%f_odu(1:ni, 1:nj, :); s(:, :, :, 8) = cbed%f_dic(1:ni, 1:nj, :)
      s(:, :, :, 9) = cbed%f_talk(1:ni, 1:nj, :)
   end subroutine get_state

   subroutine put_state(s)
      real, intent(in) :: s(ni, nj, nk_cbed, NSTATES)
      cbed%f_om1(1:ni, 1:nj, :) = s(:, :, :, 1); cbed%f_om2(1:ni, 1:nj, :) = s(:, :, :, 2)
      cbed%f_om3(1:ni, 1:nj, :) = s(:, :, :, 3); cbed%f_o2(1:ni, 1:nj, :) = s(:, :, :, 4)
      cbed%f_nh4(1:ni, 1:nj, :) = s(:, :, :, 5); cbed%f_no3(1:ni, 1:nj, :) = s(:, :, :, 6)
      cbed%f_odu(1:ni, 1:nj, :) = s(:, :, :, 7); cbed%f_dic(1:ni, 1:nj, :) = s(:, :, :, 8)
      cbed%f_talk(1:ni, 1:nj, :) = s(:, :, :, 9)
   end subroutine put_state

   ! the fluxes CBED passes to COBALT on the next step <-> a(ni, nj, 6), order of ACC_NAMES
   subroutine get_acc(a)
      real, intent(out) :: a(ni, nj, 6)
      a(:, :, 1) = cbed%cbed_b_o2_acc(1:ni, 1:nj);  a(:, :, 2) = cbed%cbed_b_dic_acc(1:ni, 1:nj)
      a(:, :, 3) = cbed%cbed_b_nh4_acc(1:ni, 1:nj); a(:, :, 4) = cbed%cbed_b_no3_acc(1:ni, 1:nj)
      a(:, :, 5) = cbed%cbed_b_alk_org_acc(1:ni, 1:nj)
      a(:, :, 6) = cbed%cbed_b_odu_acc(1:ni, 1:nj)
   end subroutine get_acc

   subroutine put_acc(a)
      real, intent(in) :: a(ni, nj, 6)
      cbed%cbed_b_o2_acc(1:ni, 1:nj) = a(:, :, 1);  cbed%cbed_b_dic_acc(1:ni, 1:nj) = a(:, :, 2)
      cbed%cbed_b_nh4_acc(1:ni, 1:nj) = a(:, :, 3); cbed%cbed_b_no3_acc(1:ni, 1:nj) = a(:, :, 4)
      cbed%cbed_b_alk_org_acc(1:ni, 1:nj) = a(:, :, 5)
      cbed%cbed_b_odu_acc(1:ni, 1:nj) = a(:, :, 6)
   end subroutine put_acc

   ! the fluxes as CBED diagnosed them during the step
   subroutine get_fluxes(f)
      real, intent(out) :: f(ni, nj, NFLUXES)
      integer :: i, j
      f(:, :, 1) = cbed%o2_flux(1:ni, 1:nj);  f(:, :, 2) = cbed%nh4_flux(1:ni, 1:nj)
      f(:, :, 3) = cbed%no3_flux(1:ni, 1:nj); f(:, :, 4) = cbed%dic_flux(1:ni, 1:nj)
      f(:, :, 5) = cbed%talk_flux(1:ni, 1:nj); f(:, :, 6) = cbed%odu_flux(1:ni, 1:nj)
      f(:, :, 7) = cbed%burial_om(1:ni, 1:nj); f(:, :, 8) = cbed%denit(1:ni, 1:nj)
      do j = 1, nj
         do i = 1, ni
            f(i, j, 9) = sum(cbed%R_dic(i, j, :) * svf(i, j, 1:nk_cbed) * dz_cbed(:))
         enddo
      enddo
      f(:, :, 10) = w(1:ni, 1:nj, 1)
   end subroutine get_fluxes

   subroutine land_to_fill()
      integer :: v, k
      do v = 1, NSTATES
         do k = 1, nk_cbed
            where (mask < 0.5) states(:, :, k, v) = FILL
         enddo
      enddo
      do v = 1, NFLUXES
         where (mask < 0.5) fluxes(:, :, v) = FILL
      enddo
   end subroutine land_to_fill

end program cbed_standalone
