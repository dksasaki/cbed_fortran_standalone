! =============================================================================
! cbed_forcing.F90 - the 13 bottom-forcing fields at any time, by linear interpolation
! in time from the forcing files.
!
! Each file (written by prepare.py) has its own time axis "time" in seconds since the
! run start, the global attributes span_start and span_end (the time span it covers),
! and some of the 13 variables on (time, lat, lon). For each file only the two records
! around the current time are held, for this rank's block; the next record is read when
! the time passes it.
!
! The rules are those of numpy.interp (as standard.TimeAxis.interpolate in Python):
! linear between samples; between a span edge and the nearest sample the value is held;
! with periodic = .true. the span is repeated (period = span_end - span_start).
! =============================================================================
module cbed_forcing
   use cbed_log, only: fatal
   use cbed_domain, only: domain_type
   use cbed_netcdf, only: open_input, var_id, read_axis, read_global_att, read_record, &
                          check
   use netcdf, only: nf90_inq_varid, nf90_close, NF90_NOERR
   implicit none
   private
   public :: NFORCING, FORCING_NAMES, forcing_type, open_forcing, forcing_values, &
             check_span, close_forcing
   public :: F_FNTOT, F_O2, F_NO3, F_DIC, F_ALK, F_NH4, F_TEMP, F_ARAG, F_CALC, F_SITOT, &
             F_LITH, F_FETOT, F_PTOT

   integer, parameter :: NFORCING = 13
   character(len=16), parameter :: FORCING_NAMES(NFORCING) = (/ character(len=16) :: &
      'fntot_btm', 'btm_o2', 'btm_no3', 'btm_dic', 'btm_alk', 'nh4_btm', 'btm_temp', &
      'fcadet_arag_btm', 'fcadet_calc_btm', 'fsitot_btm', 'flithdet_btm', 'ffetot_btm', &
      'fptot_btm' /)
   ! the position of each field in FORCING_NAMES (and in the values of forcing_values)
   integer, parameter :: F_FNTOT = 1, F_O2 = 2, F_NO3 = 3, F_DIC = 4, F_ALK = 5, F_NH4 = 6, &
                         F_TEMP = 7, F_ARAG = 8, F_CALC = 9, F_SITOT = 10, F_LITH = 11, &
                         F_FETOT = 12, F_PTOT = 13

   type file_type
      character(len=512) :: path = ''
      integer :: ncid = -1
      real, allocatable :: times(:)        ! sample times [s since the run start]
      real :: span_start = 0.0, span_end = 0.0
      integer :: nvar = 0
      integer :: slot(NFORCING) = 0        ! position in FORCING_NAMES of each variable
      integer :: varid(NFORCING) = 0
      integer :: ka = 0, kb = 0            ! records held in a and b
      real, allocatable :: a(:,:,:), b(:,:,:)   ! (ni, nj, nvar)
      ! periodic: the times modulo the period, sorted and extended by one sample at each
      ! end (as numpy.interp with period), and the record number of each
      real, allocatable :: xp(:)
      integer, allocatable :: record(:)
   end type file_type

   type forcing_type
      type(file_type), allocatable :: files(:)
      logical :: periodic = .false.
   end type forcing_type

contains

   subroutine open_forcing(paths, periodic, dom, forcing)
      character(len=*), intent(in) :: paths(:)
      logical, intent(in) :: periodic
      type(domain_type), intent(in) :: dom
      type(forcing_type), intent(out) :: forcing

      integer :: f, v, varid, found(NFORCING)

      forcing%periodic = periodic
      allocate(forcing%files(size(paths)))
      found = 0
      do f = 1, size(paths)
         associate (file => forcing%files(f))
            file%path = paths(f)
            file%ncid = open_input(paths(f))
            call read_axis(file%ncid, 'time', paths(f), file%times)
            file%span_start = read_global_att(file%ncid, 'span_start', paths(f))
            file%span_end = read_global_att(file%ncid, 'span_end', paths(f))
            do v = 1, NFORCING
               if (nf90_inq_varid(file%ncid, trim(FORCING_NAMES(v)), varid) /= NF90_NOERR) cycle
               file%nvar = file%nvar + 1
               file%slot(file%nvar) = v
               file%varid(file%nvar) = varid
               found(v) = found(v) + 1
            enddo
            allocate(file%a(dom%ni, dom%nj, file%nvar), file%b(dom%ni, dom%nj, file%nvar))
            if (periodic) call periodic_axis(file)
         end associate
      enddo
      do v = 1, NFORCING
         if (found(v) /= 1) call fatal('forcing variable '//trim(FORCING_NAMES(v))// &
                                       ' must be in exactly one forcing file')
      enddo
   end subroutine open_forcing

   ! without periodic, every step mid-time must lie in the span of every file
   subroutine check_span(forcing, t_first, t_last)
      type(forcing_type), intent(in) :: forcing
      real, intent(in) :: t_first, t_last
      integer :: f
      if (forcing%periodic) return
      do f = 1, size(forcing%files)
         if (t_first < forcing%files(f)%span_start .or. t_last > forcing%files(f)%span_end) &
            call fatal('the run is outside the time span of '//trim(forcing%files(f)%path)// &
                       '; set periodic = .true. to repeat the forcing')
      enddo
   end subroutine check_span

   ! the 13 fields at time t [s since the run start], this rank's block
   subroutine forcing_values(forcing, t, dom, values)
      type(forcing_type), intent(inout) :: forcing
      real, intent(in) :: t
      type(domain_type), intent(in) :: dom
      real, intent(out) :: values(dom%ni, dom%nj, NFORCING)

      integer :: f, v, k1, k2
      real :: x, x1, x2

      do f = 1, size(forcing%files)
         associate (file => forcing%files(f))
            if (forcing%periodic) then
               x = modulo(t, file%span_end - file%span_start)
               call bracket(file%xp, x, k1, k2)
               x1 = file%xp(k1); x2 = file%xp(k2)
               k1 = file%record(k1); k2 = file%record(k2)
            else
               x = t
               call bracket(file%times, x, k1, k2)
               x1 = file%times(k1); x2 = file%times(k2)
            endif
            call hold_records(file, k1, k2, dom)
            do v = 1, file%nvar
               if (x2 > x1) then          ! numpy.interp: slope * (x - x1) + f1
                  values(:, :, file%slot(v)) = (file%b(:, :, v) - file%a(:, :, v)) / (x2 - x1) &
                                               * (x - x1) + file%a(:, :, v)
               else
                  values(:, :, file%slot(v)) = file%a(:, :, v)
               endif
            enddo
         end associate
      enddo
   end subroutine forcing_values

   ! k1, k2 with xs(k1) <= x < xs(k2), or k1 = k2 = the edge sample outside the samples
   subroutine bracket(xs, x, k1, k2)
      real, intent(in) :: xs(:)
      real, intent(in) :: x
      integer, intent(out) :: k1, k2
      integer :: lo, hi, mid, n
      n = size(xs)
      if (x < xs(1)) then
         k1 = 1; k2 = 1
      else if (x >= xs(n)) then
         k1 = n; k2 = n
      else
         lo = 1; hi = n
         do while (hi - lo > 1)
            mid = (lo + hi) / 2
            if (xs(mid) <= x) then
               lo = mid
            else
               hi = mid
            endif
         enddo
         k1 = lo; k2 = hi
      endif
   end subroutine bracket

   ! make a hold record k1 and b record k2 (reading only what is not held yet)
   subroutine hold_records(file, k1, k2, dom)
      type(file_type), intent(inout) :: file
      integer, intent(in) :: k1, k2
      type(domain_type), intent(in) :: dom
      integer :: v
      if (k1 == file%ka .and. k2 == file%kb) return
      if (k1 == file%kb) then
         file%a = file%b
      else
         do v = 1, file%nvar
            call read_record(file%ncid, file%varid(v), k1, dom, file%a(:, :, v))
         enddo
      endif
      if (k2 == k1) then
         file%b = file%a
      else
         do v = 1, file%nvar
            call read_record(file%ncid, file%varid(v), k2, dom, file%b(:, :, v))
         enddo
      endif
      file%ka = k1
      file%kb = k2
   end subroutine hold_records

   ! numpy.interp(period=P): xp = times mod P, sorted, with xp(last) - P in front and
   ! xp(first) + P at the end
   subroutine periodic_axis(file)
      type(file_type), intent(inout) :: file
      integer :: n, i, j, kt
      real :: period, xt
      real, allocatable :: xs(:)
      integer, allocatable :: ks(:)

      period = file%span_end - file%span_start
      if (period <= 0.0) &
         call fatal(trim(file%path)//': periodic forcing needs span_end > span_start')
      n = size(file%times)
      allocate(xs(n), ks(n))
      xs = modulo(file%times, period)
      ks = (/ (i, i = 1, n) /)
      do i = 2, n                           ! insertion sort (stable, as numpy argsort here)
         xt = xs(i); kt = ks(i); j = i - 1
         do while (j >= 1)
            if (xs(j) <= xt) exit
            xs(j+1) = xs(j); ks(j+1) = ks(j); j = j - 1
         enddo
         xs(j+1) = xt; ks(j+1) = kt
      enddo
      allocate(file%xp(n+2), file%record(n+2))
      file%xp(1) = xs(n) - period;  file%record(1) = ks(n)
      file%xp(2:n+1) = xs;          file%record(2:n+1) = ks
      file%xp(n+2) = xs(1) + period; file%record(n+2) = ks(1)
   end subroutine periodic_axis

   subroutine close_forcing(forcing)
      type(forcing_type), intent(inout) :: forcing
      integer :: f
      do f = 1, size(forcing%files)
         call check(nf90_close(forcing%files(f)%ncid), 'close '//trim(forcing%files(f)%path))
      enddo
   end subroutine close_forcing

end module cbed_forcing
