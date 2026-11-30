! =============================================================================
! stubs.F90 - stand-ins for the FMS / generic-tracer modules that generic_CBED.F90 uses,
! so that the model's own generic_CBED.F90 compiles on its own, for the block of
! columns of one MPI rank (cbed_standalone).
!
! Only what CBED's column calculation reads is real: the COBALT fields it uses
! (cobalt_types), and the porosity (data_override). Restart I/O, diagnostics,
! domains and the tracer list do nothing. open_file returns .false., so
! generic_CBED_reg_diagnostics skips the restart read.
!
! Compiled with -r8 (Intel), as the model: "real" is 8 bytes.
! =============================================================================

module time_manager_mod
   implicit none
   type time_type
      integer :: seconds = 0, days = 0
   end type time_type
end module time_manager_mod


module field_manager_mod
   implicit none
   integer, parameter :: fm_string_len = 128, fm_path_name_len = 512
end module field_manager_mod


module mpp_domains_mod
   implicit none
   type domain2D
      integer :: dummy = 0
   end type domain2D
contains
   subroutine mpp_define_io_domain(domain, layout)
      type(domain2D), intent(inout) :: domain
      integer, intent(in) :: layout(2)
   end subroutine mpp_define_io_domain
end module mpp_domains_mod


module mpp_mod
   implicit none
   integer, save :: null_unit = 0
   logical, save :: null_open = .false.
contains
   ! CBED writes 3 checksum lines every time step: send them to a scratch file (one per
   ! rank), which the driver rewinds after every step (so it stays a few lines long)
   integer function stdout()
      if (.not. null_open) then
         open(newunit=null_unit, status='scratch', action='readwrite')
         null_open = .true.
      endif
      stdout = null_unit
   end function stdout
end module mpp_mod


module fms_mod
   use mpp_mod, only: stdout
   implicit none
   integer, parameter :: NOTE = 0, WARNING = 1, FATAL = 2
contains
   subroutine error_mesg(routine, message, level)
      character(len=*), intent(in) :: routine, message
      integer, intent(in) :: level
      write(*, '(a)') 'error_mesg from '//trim(routine)//': '//trim(message)
      if (level == FATAL) stop 1
   end subroutine error_mesg
end module fms_mod


module data_override_mod
   implicit none
   ! the porosity of this rank's block (1:ni, 1:nj), set by the driver from static.nc
   real, allocatable, save :: por_field(:,:)
contains
   ! CBED reads its porosity with data_override('OCN', 'por', por(isc:iec,jsc:jec,1), model_time)
   subroutine data_override(gridname, fieldname, data, time, override)
      use time_manager_mod, only: time_type
      character(len=*), intent(in) :: gridname, fieldname
      real, dimension(:,:), intent(inout) :: data
      type(time_type), intent(in) :: time
      logical, intent(out), optional :: override
      if (trim(fieldname) == 'por') data = por_field
      if (present(override)) override = .true.
   end subroutine data_override
end module data_override_mod


module fms2_io_mod
   use mpp_domains_mod, only: domain2D
   implicit none
   type FmsNetcdfDomainFile_t
      integer :: dummy = 0
   end type FmsNetcdfDomainFile_t
   interface register_restart_field
      module procedure rrf_2d, rrf_3d
   end interface
   interface register_axis
      module procedure ra_char, ra_int
   end interface
contains
   logical function open_file(fileobj, path, mode, domain, is_restart)
      type(FmsNetcdfDomainFile_t), intent(inout) :: fileobj
      character(len=*), intent(in) :: path, mode
      type(domain2D), pointer :: domain
      logical, intent(in), optional :: is_restart
      open_file = .false.
   end function open_file
   subroutine close_file(fileobj)
      type(FmsNetcdfDomainFile_t), intent(inout) :: fileobj
   end subroutine close_file
   subroutine read_restart(fileobj)
      type(FmsNetcdfDomainFile_t), intent(inout) :: fileobj
   end subroutine read_restart
   subroutine write_restart(fileobj)
      type(FmsNetcdfDomainFile_t), intent(inout) :: fileobj
   end subroutine write_restart
   subroutine rrf_2d(fileobj, name, data, dims)
      type(FmsNetcdfDomainFile_t), intent(inout) :: fileobj
      character(len=*), intent(in) :: name
      real, dimension(:,:), intent(in) :: data
      character(len=*), dimension(:), intent(in) :: dims
   end subroutine rrf_2d
   subroutine rrf_3d(fileobj, name, data, dims)
      type(FmsNetcdfDomainFile_t), intent(inout) :: fileobj
      character(len=*), intent(in) :: name
      real, dimension(:,:,:), intent(in) :: data
      character(len=*), dimension(:), intent(in) :: dims
   end subroutine rrf_3d
   subroutine ra_char(fileobj, name, x)
      type(FmsNetcdfDomainFile_t), intent(inout) :: fileobj
      character(len=*), intent(in) :: name, x
   end subroutine ra_char
   subroutine ra_int(fileobj, name, n)
      type(FmsNetcdfDomainFile_t), intent(inout) :: fileobj
      character(len=*), intent(in) :: name
      integer, intent(in) :: n
   end subroutine ra_int
   subroutine register_field(fileobj, name, vtype, dims)
      type(FmsNetcdfDomainFile_t), intent(inout) :: fileobj
      character(len=*), intent(in) :: name, vtype
      character(len=*), dimension(:), intent(in) :: dims
   end subroutine register_field
end module fms2_io_mod


module diag_manager_mod
   use time_manager_mod, only: time_type
   implicit none
   interface send_data
      module procedure sd_2d, sd_3d
   end interface
contains
   integer function register_diag_field(module_name, field_name, axes, init_time, long_name, &
                                        units, missing_value)
      character(len=*), intent(in) :: module_name, field_name
      integer, dimension(:), intent(in) :: axes
      type(time_type), intent(in) :: init_time
      character(len=*), intent(in), optional :: long_name, units
      real, intent(in), optional :: missing_value
      register_diag_field = -1
   end function register_diag_field
   integer function diag_axis_init(name, data, units, cart_name, long_name, direction)
      character(len=*), intent(in) :: name, units, cart_name
      real, dimension(:), intent(in) :: data
      character(len=*), intent(in), optional :: long_name
      integer, intent(in), optional :: direction
      diag_axis_init = -1
   end function diag_axis_init
   logical function sd_2d(id, field, time, rmask, is_in, js_in, ie_in, je_in, ks_in, ke_in)
      integer, intent(in) :: id
      real, dimension(:,:), intent(in) :: field
      type(time_type), intent(in) :: time
      real, dimension(:,:), intent(in), optional :: rmask
      integer, intent(in), optional :: is_in, js_in, ie_in, je_in, ks_in, ke_in
      sd_2d = .false.
   end function sd_2d
   logical function sd_3d(id, field, time, rmask, is_in, js_in, ie_in, je_in, ks_in, ke_in)
      integer, intent(in) :: id
      real, dimension(:,:,:), intent(in) :: field
      type(time_type), intent(in) :: time
      real, dimension(:,:,:), intent(in), optional :: rmask
      integer, intent(in), optional :: is_in, js_in, ie_in, je_in, ks_in, ke_in
      sd_3d = .false.
   end function sd_3d
end module diag_manager_mod


module g_tracer_utils
   use mpp_domains_mod, only: domain2D
   implicit none
   type g_tracer_type
      integer :: dummy = 0
   end type g_tracer_type
contains
   subroutine g_tracer_get_domain(domain)
      type(domain2D), pointer :: domain
      domain => null()
   end subroutine g_tracer_get_domain
   ! CBED passes its bottom fluxes to COBALT with this; nothing to do in a column run
   subroutine g_tracer_set_values(list, name, member, array, isd, jsd)
      type(g_tracer_type), pointer :: list
      character(len=*), intent(in) :: name, member
      integer, intent(in) :: isd, jsd
      real, dimension(isd:,jsd:), intent(in) :: array
   end subroutine g_tracer_set_values
   ! imported by generic_CBED.F90 but not called
   subroutine g_tracer_get_common()
   end subroutine g_tracer_get_common
   subroutine g_tracer_get_values()
   end subroutine g_tracer_get_values
   subroutine g_tracer_get_pointer()
   end subroutine g_tracer_get_pointer
   integer function g_register_diag_field()
      g_register_diag_field = -1
   end function g_register_diag_field
   logical function g_send_data()
      g_send_data = .false.
   end function g_send_data
end module g_tracer_utils


module cobalt_types
   ! constants as in the model's cobalt_types.F90
   implicit none
   integer, parameter :: NUM_PHYTO = 4, DIAZO = 1, LARGE = 2, MEDIUM = 3, SMALL = 4
   real, parameter :: sperd = 24.0 * 3600.0
   real, parameter :: spery = 365.25 * sperd
   real, parameter :: epsln = 1.0e-30
   real, parameter :: missing_value1 = -1.0e+10

   type phytoplankton
      real, dimension(:,:,:), allocatable :: f_n, vmove
   end type phytoplankton

   ! the COBALT fields generic_CBED.F90 reads or writes. The CBED column calculation uses
   ! Rho_0, c_2_n, zt, f_nh4, btm_o2/no3/dic/alk/temp, fntot_btm and the w components
   ! (f_cadet_arag_btf, f_cadet_calc_btf, fsitot_btm, f_lithdet_btf, ffetot_btm, fptot_btm);
   ! the rest is only in COBALT's own sediment section at the end of update_from_source.
   type generic_COBALT_type
      logical :: do_external_source = .false., cased_steady = .false., do_fnso4red_sed = .false.
      real :: Rho_0 = 1035.0, c_2_n = 106.0/16.0, c_2_n_kelp = 9.0
      real :: alk_2_n_denit = 0.0, alpha_cased = 0.0, beta_cased = 0.0, bottom_thickness = 1.0
      real :: Co_cased = 0.0, fe_coast = 0.0, ffe_geotherm_ratio = 0.0, ffe_sed_max = 0.0
      real :: gamma_cased = 0.0, k_no3_denit = 1.0, n_2_n_denit = 0.0, o2_2_nh4 = 0.0, o2_min = 0.0
      real :: phi_deepresp_cased = 0.0, phi_surfresp_cased = 0.0, scale_burial = 1.0, wsink = 0.0
      real :: z_burial = 1.0, z_denit = 1.0, z_sed = 1.0, burial_frac = 0.0
      real, dimension(:,:), allocatable :: b_alk, b_dic, b_fed, b_nh4, b_no3, b_o2, b_po4, b_sio4
      real, dimension(:,:), allocatable :: btm_alk, btm_dic, btm_no3, btm_o2, btm_omega_calc, &
                                           btm_temp
      real, dimension(:,:), allocatable :: cased_redis_coef, cased_redis_delz, fcased_burial, &
                                           fcased_redis
      real, dimension(:,:), allocatable :: fcased_redis_surfresp, ffe_geotherm, ffe_sed, ffetot_btm
      real, dimension(:,:), allocatable :: fn_burial, fno3denit_sed, fnoxic_sed, fnso4red_sed, &
                                           fntot_btm
      real, dimension(:,:), allocatable :: fp_burial, fptot_btm, frac_burial, fsitot_btm
      real, dimension(:,:), allocatable :: n_det_override, rho_dzt_bot
      real, dimension(:,:,:), allocatable :: f_cadet_arag_btf, f_cadet_calc_btf, f_cased, &
                                             f_lithdet_btf
      real, dimension(:,:,:), allocatable :: f_ndet, f_ndet_btf, f_nh4, f_o2, jfe_coast, &
                                             omega_calc, zt
   end type generic_COBALT_type
end module cobalt_types
