! =============================================================================
! cbed_config.F90 - the run settings, read from the namelist file cbed.nml.
!
! prepare.py writes cbed.nml (or one namelist per segment, cbed.seg01.nml, ...) into the
! run directory; it can be edited. Every rank reads the file itself (it is small).
! Times are seconds since the origin of the forcing time axes (the start of the whole
! run); start_time is where this run (segment) starts.
! =============================================================================
module cbed_config
   use cbed_log, only: fatal
   implicit none
   private
   public :: config_type, read_config, MAX_FILES, MAX_FIELDS, PATH_LEN, NAME_LEN

   integer, parameter :: MAX_FILES = 16, MAX_FIELDS = 32
   integer, parameter :: PATH_LEN = 512, NAME_LEN = 32

   type config_type
      character(len=PATH_LEN) :: forcing_files(MAX_FILES) = ''
      integer :: n_forcing = 0
      character(len=PATH_LEN) :: static_file = 'static.nc', initial_file = 'initial.nc'
      real :: start_time = 0.0             ! [s since the forcing time origin] this run starts
      real :: dt = 0.0                     ! model step [s]
      integer :: nsteps = 0                ! run length = nsteps * dt
      integer :: output_every = 0          ! steps averaged into one output record
      logical :: periodic = .false.        ! repeat the forcing span (a climatology)
      character(len=64) :: start_date = ''
      character(len=64) :: calendar = 'standard'
      real :: rho0 = 1035.0
      logical :: adaptive = .true.
      character(len=PATH_LEN) :: output_file = 'cbed_output.nc'
      character(len=PATH_LEN) :: restart_file = 'generic_CBED.res.nc'
      character(len=NAME_LEN) :: output_fields(MAX_FIELDS) = ''
      integer :: n_fields = 0
      integer :: deflate_level = 1
      integer :: layout(2) = (/ 1, 1 /)
      character(len=PATH_LEN) :: mask_table = ''
   end type config_type

contains

   ! read the namelist &cbed_nml from path; stop with a message on any problem
   subroutine read_config(path, cfg)
      character(len=*), intent(in) :: path
      type(config_type), intent(out) :: cfg

      character(len=PATH_LEN) :: forcing_files(MAX_FILES), static_file, initial_file
      character(len=PATH_LEN) :: output_file, restart_file, mask_table
      character(len=NAME_LEN) :: output_fields(MAX_FIELDS)
      character(len=64) :: start_date, calendar
      real :: start_time, dt, rho0
      integer :: nsteps, output_every, deflate_level, layout(2), unit, ios
      logical :: periodic, adaptive
      namelist /cbed_nml/ forcing_files, static_file, initial_file, start_time, dt, nsteps, &
         output_every, periodic, start_date, calendar, rho0, adaptive, output_file, &
         restart_file, output_fields, deflate_level, layout, mask_table

      forcing_files = cfg%forcing_files; static_file = cfg%static_file
      initial_file = cfg%initial_file; start_time = cfg%start_time
      dt = cfg%dt; nsteps = cfg%nsteps
      output_every = cfg%output_every; periodic = cfg%periodic
      start_date = cfg%start_date; calendar = cfg%calendar; rho0 = cfg%rho0
      adaptive = cfg%adaptive; output_file = cfg%output_file
      restart_file = cfg%restart_file; output_fields = cfg%output_fields
      deflate_level = cfg%deflate_level; layout = cfg%layout; mask_table = cfg%mask_table

      open(newunit=unit, file=path, status='old', action='read', iostat=ios)
      if (ios /= 0) call fail('cannot open '//trim(path))
      read(unit, nml=cbed_nml, iostat=ios)
      if (ios /= 0) call fail('cannot read &cbed_nml in '//trim(path)// &
                              ' (a misspelled name, or a value of the wrong type)')
      close(unit)

      cfg%forcing_files = forcing_files; cfg%static_file = static_file
      cfg%initial_file = initial_file; cfg%start_time = start_time
      cfg%dt = dt; cfg%nsteps = nsteps
      cfg%output_every = output_every; cfg%periodic = periodic
      cfg%start_date = start_date; cfg%calendar = calendar; cfg%rho0 = rho0
      cfg%adaptive = adaptive; cfg%output_file = output_file
      cfg%restart_file = restart_file; cfg%output_fields = output_fields
      cfg%deflate_level = deflate_level; cfg%layout = layout; cfg%mask_table = mask_table
      cfg%n_forcing = count(len_trim(forcing_files) > 0)
      cfg%n_fields = count(len_trim(output_fields) > 0)

      if (cfg%n_forcing == 0) call fail('forcing_files is empty')
      if (cfg%dt <= 0.0) call fail('dt must be > 0')
      if (cfg%nsteps <= 0) call fail('nsteps must be > 0')
      if (cfg%output_every <= 0) call fail('output_every must be > 0')
      if (any(cfg%layout <= 0)) call fail('layout must be two positive numbers')
      if (cfg%deflate_level < 0 .or. cfg%deflate_level > 9) &
         call fail('deflate_level must be 0 to 9')
   end subroutine read_config

   subroutine fail(message)
      character(len=*), intent(in) :: message
      call fatal('cbed.nml: '//trim(message))
   end subroutine fail

end module cbed_config
