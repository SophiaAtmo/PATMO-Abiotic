program test
  use patmo
  implicit none

  ! 1. Run settings. Edit here, then run make and ./test in build/.
  !    ./test --show-settings [run.nml] prints the effective settings without writing files.
  !    ./test --check-last rechecks the last saved profile without advancing the model.
  real*8, parameter :: secondsPerSol = 88775.244d0
  real*8, parameter :: secondsPerEarthYear = 365.25d0*86400d0
  real*8, parameter :: step_growth = 1.5d0
  integer, parameter :: steady_outputs = 3
  real*8, parameter :: photo_floor = 1d-25       ! s^-1, relative-change denominator only
  real*8, parameter :: recalibrate_at = 2d-3     ! Full-grid anchor after a 0.2% change

  ! CSV columns in the requested order. Use patmo_idx_O_1D for excited O.
  ! Remove or reorder entries here. The full profiles and budgets always use all gases.
  integer, parameter :: species_to_output(*) = (/ &
       patmo_idx_O,   patmo_idx_O2,   patmo_idx_N2,   patmo_idx_O3,   patmo_idx_CO2, &
       patmo_idx_CO,  patmo_idx_O_1D, patmo_idx_H2,   patmo_idx_H,    patmo_idx_OH,  &
       patmo_idx_H2O, patmo_idx_HO2,  patmo_idx_H2O2, patmo_idx_HOCO, patmo_idx_Ar /)

  real*8 :: t, dt, tend, output_dt, next_output, convergence
  logical :: adaptive_photo, reduced_spectrum
  real*8 :: photo_change_limit, spectrum_tolerance
  integer :: accepted_steps=0, extended_steps=0, retried_steps=0, replayed_windows=0
  real*8 :: largest_extension_change=0d0, largest_grid_error=0d0
  real*8 :: max_photo_step_s, steady_fraction_per_sol
  logical :: stop_at_steady, write_profiles, write_boundary, write_reactions, write_columns
  logical :: write_hydro, write_species, write_j, write_opacity, write_transport
  integer :: output_index, steady_count, limiting_cell, limiting_species
  integer :: profile_unit, budget_unit, rate_unit, column_unit, element_unit
  integer, allocatable :: selected(:)
  character(len=*), parameter :: profile_file = 'mars_profiles.dat'

  ! Edit the number of Earth years in settings.xlsx (Settings!C23).
  ! For a local trial, e.g. tend = 2d0 * secondsPerEarthYear, then make.
  tend      = end_time_years * secondsPerEarthYear
  output_dt = output_interval    ! 1 sol
  dt        = initial_step       ! 1d-6 s, first outer step
  ! Photolysis. Set both switches to .false. for v2 time steps and full spectra.
  adaptive_photo     = .true.    ! Extend the v2 interval only while J changes slowly.
  reduced_spectrum   = .true.    ! Correct intermediate J against the full grid.
  photo_change_limit = 1d-3      ! Maximum fractional change on an extended step.
  spectrum_tolerance = 1d-4      ! Repeat the interval at full resolution if exceeded.
  ! Default limit is one sol in adaptive mode, workbook maxPhotoStep_s in v2 mode.
  ! A positive number here (or in run.nml) overrides this upper limit in seconds.
  max_photo_step_s   = -huge(0d0)
  stop_at_steady = .true.                     ! Check at consecutive outputs after t = 0
  steady_fraction_per_sol = steady_tolerance   ! 1d-6 per sol

  ! Time series at t = 0, each output_dt and the actual stop time.
  write_profiles  = .true.   ! mars_profiles.dat, all layers and gases
  write_boundary  = .true.   ! mars_boundary_fluxes.dat, including reservoir exchange
  write_reactions = .true.   ! mars_reaction_columns.dat, events per cm2 per s
  write_columns   = .true.   ! Species columns, element columns and total mass

  ! Initial and final files. Disabled files are left untouched.
  write_hydro     = .true.   ! Initial and final pressure profiles
  write_species   = .true.   ! Final number densities and mixing ratios
  write_j         = .true.   ! Final photolysis rates
  write_opacity   = .true.   ! Final optical depth and direct transmission
  write_transport = .true.   ! Final upward fluxes at layer interfaces

  ! 2. Initialize the Mars column. A supplied namelist overrides only its listed values.
  call patmo_readRunOptions(tend, output_dt, dt)
  call patmo_init()
  if (reduced_spectrum) call prepare_reduced_spectrum()
  call patmo_openHistory()
  t = 0d0
  steady_count = 0
  output_index = 0
  print '(A,G0.9,A,G0.8)', 'Run end [Earth years] = ', tend/secondsPerEarthYear, &
        ', output interval [sol] = ', output_dt/secondsPerSol
  call patmo_dumpHistory(t, convergence)
  if (write_hydro) call patmo_dumpHydrostaticProfile('hydrostat.out', t)

  ! 3. Use the output index to avoid accumulated rounding and duplicate final records.
  do while (t < tend)
    output_index = output_index + 1
    next_output = min(tend, output_index*output_dt)
    if (tend - next_output <= 4d0*spacing(tend)) next_output = tend

    ! Each output has fresh full-grid J, also used to start the following step.
    call advance_to_output(next_output)
    call patmo_dumpHistory(t, convergence)
    print '(A,F6.2,A,G0.9,A,ES14.6)', 'Progress ', 100d0*(t/tend), ' %   t [yr] = ', t/secondsPerEarthYear, &
          '   max fractional tendency per sol = ', convergence
    steady_count = merge(steady_count + 1, 0, convergence < steady_fraction_per_sol)
    if (stop_at_steady .and. steady_count >= steady_outputs) exit
  end do
  call patmo_closeHistory()

  ! 4. Dump the accepted state at t. Do not advance another step for output.
  if (write_species) then
    call patmo_dumpSpeciesCsv('final_species_number_density.csv', t, mixing_ratio=.false.)
    call patmo_dumpSpeciesCsv('final_species_mixing_ratio.csv', t, mixing_ratio=.true.)
  end if
  if (write_hydro)     call patmo_dumpHydrostaticProfile('hydrostatEnd.out', t)
  if (write_j)         call patmo_dumpJValue('jvalue.dat', t)
  if (write_opacity)   call patmo_dumpOpacity('opacity.dat', t)
  if (write_transport) call patmo_dumpAllDiffusionToFile('Transport_final.csv', t)

  if (stop_at_steady .and. steady_count >= steady_outputs) then
    print '(A,I0,A,G0.9)', 'Tendency criterion met at ', steady_outputs, ' outputs. Final time [yr] = ', t/secondsPerEarthYear
  else
    print '(A,G0.9)', 'Requested end time reached [yr] = ', t/secondsPerEarthYear
  end if
  call report_state(t, convergence)
  print '(A,4(1X,I0))', 'Steps accepted, extended, retried, windows replayed:', &
       accepted_steps, extended_steps, retried_steps, replayed_windows
  print '(A,4(1X,I0))', 'Photolysis points full, reduced, calls full, reduced:', &
       spectralPoints, reduced_points, full_calls, reduced_calls
  print '(A,2(1X,ES12.4))', 'Max J change on extended steps, max spectral check error:', &
       largest_extension_change, largest_grid_error

contains

  real*8 function j_change(before, after)
    real*8, intent(in) :: before(:,:), after(:,:)
    ! An absolute floor avoids dividing by effectively dark channels.
    j_change=maxval(abs(after-before)/max(abs(after),abs(before),photo_floor))
  end function

  subroutine advance_to_output(goal)
    real*8, intent(in) :: goal
    real*8 :: start_n(cellsNumber,speciesNumber), start_j(cellsNumber,photoReactionsNumber)
    real*8 :: start_t, start_dt, endpoint, start_change
    integer :: start_steps, start_extended
    logical :: ok, solver_failed

    do while (t < goal)
      start_n=nall
      start_j=krate(:,chemReactionsNumber+1:)
      start_t=t
      start_dt=dt
      start_change=largest_extension_change
      start_steps=accepted_steps
      start_extended=extended_steps
      endpoint=goal
      if (reduced_spectrum) endpoint=min(goal,t+secondsPerSol)
      if (goal-endpoint<=4d0*spacing(goal)) endpoint=goal
      call advance_window(endpoint, reduced_spectrum, adaptive_photo, max_photo_step_s, ok, solver_failed)
      if (.not.ok) then
        ! Nothing has yet been written. Undo this window, including its clock
        ! and all species, then recompute with the original grid and cadence.
        nall=start_n
        krate(:,chemReactionsNumber+1:)=start_j
        t=start_t
        dt=min(start_dt,max_photo_step)
        ! Even a nominal 10,000 s step can be too long for a cold start.
        ! A failed solver trial gets one restart from the workbook first step.
        if (solver_failed) dt=min(dt,initial_step)
        largest_extension_change=start_change
        accepted_steps=start_steps
        extended_steps=start_extended
        replayed_windows=replayed_windows+1
        call advance_window(endpoint,.false.,.false.,min(max_photo_step_s,max_photo_step),ok,solver_failed)
        if (.not.ok) error stop 'Full spectral replay failed'
      end if
    end do
  end subroutine advance_to_output

  subroutine advance_window(goal, compact, adaptive, cap, ok, solver_failed)
    real*8, intent(in) :: goal, cap
    logical, intent(in) :: compact, adaptive
    logical, intent(out) :: ok, solver_failed
    real*8 :: old_n(cellsNumber,speciesNumber)
    real*8, dimension(cellsNumber,photoReactionsNumber) :: previous,anchor,scale,estimate
    real*8 :: remaining, h, change, discrepancy, base
    logical :: extended, success, calibrated, full

    ok=.false.
    solver_failed=.false.
    base=merge(min(max_photo_step,cap),cap,adaptive)
    calibrated=.false.
    do while (t < goal)
      remaining=goal-t
      h=min(dt,remaining,cap)
      if (adaptive .and. remaining-h<=4d0*spacing(goal)) h=remaining
      if (t+h<=t) error stop 'Outer step too small to advance the simulation clock'
      extended=adaptive .and. h-base>4d0*spacing(goal)
      previous=krate(:,chemReactionsNumber+1:)
      if (extended) old_n=nall

      ! Anchor every channel and layer separately. The smaller grid estimates
      ! J(t)/J(anchor), never the absolute full-grid photolysis rate by itself.
      if (compact .and. .not.calibrated .and. h<remaining) then
        anchor=previous
        call reduced_photolysis(estimate)
        if (any(estimate<=1d-100 .and. anchor>photo_floor)) return
        scale=1d0
        where (estimate>1d-100) scale=anchor/estimate
        calibrated=.true.
      end if

      if (adaptive .or. compact) then
        call integrate_chemistry(h,success)
        if (.not.success) then
          solver_failed=.true.
          return
        end if
      else
        call integrate_chemistry(h)
      end if
      full=.not.calibrated .or. h==remaining .or. t+h>=goal
      if (calibrated) then
        call reduced_photolysis(estimate)
        estimate=estimate*scale
        if (.not.all(ieee_is_finite(estimate))) return
        if (j_change(anchor,estimate)>recalibrate_at) full=.true.
      end if
      if (full) then
        call update_photolysis()
        if (calibrated) then
          discrepancy=j_change(estimate,krate(:,chemReactionsNumber+1:))
          largest_grid_error=max(largest_grid_error,discrepancy)
          if (discrepancy>spectrum_tolerance) return
        end if
      else
        krate(:,chemReactionsNumber+1:)=estimate
      end if
      change=j_change(previous,krate(:,chemReactionsNumber+1:))

      ! If an extended trial changes shielding too much, discard it and retry.
      if (extended) then
        if (change>photo_change_limit) then
          nall=old_n
          krate(:,chemReactionsNumber+1:)=previous
          retried_steps=retried_steps+1
          dt=max(base,0.5d0*h)
          cycle
        end if
        extended_steps=extended_steps+1
        largest_extension_change=max(largest_extension_change,change)
      end if
      if (full) calibrated=.false.
      accepted_steps=accepted_steps+1
      t=t+h
      if (h==remaining) t=goal
      ! Grow through the very short initial steps faster only while J is stable.
      ! DLSODES still controls all of its internal substeps and tolerances.
      if (adaptive .and. dt<base .and. change<0.1d0*photo_change_limit) then
        dt=min(8d0*h,base)
      else if (adaptive .and. dt>=base) then
        dt=min(cap,max(base,min(2d0*dt,h*0.85d0*photo_change_limit/max(change,1d-30))))
      else
        dt=min(step_growth*h,base)
      end if
    end do
    ok=.true.
  end subroutine advance_window

  ! Optional command line controls. The normal ./test run needs no namelist.
  subroutine patmo_readRunOptions(duration_s, output_interval_s, initial_step_s)
    use iso_fortran_env, only: output_unit
    real*8, intent(inout) :: duration_s, output_interval_s, initial_step_s
    real*8, parameter :: unset = -huge(0d0)
    real*8 :: end_time_yr, end_time_s
    character(len=maxNameLength) :: output_species(chemSpeciesNumber)
    character(len=1024) :: argument
    character(len=256) :: message
    integer :: unit, ios, argc, first
    logical :: show_settings
    namelist /mars_run/ end_time_yr, end_time_s, output_interval_s, initial_step_s, max_photo_step_s, &
         adaptive_photo, reduced_spectrum, photo_change_limit, spectrum_tolerance, &
         stop_at_steady, steady_fraction_per_sol, output_species, write_profiles, write_boundary, &
         write_reactions, write_columns, write_hydro, write_species, write_j, write_opacity, write_transport

    output_species = ''
    end_time_yr = unset
    end_time_s  = unset
    argc = command_argument_count()
    argument = ''
    if (argc > 0) call get_command_argument(1, argument)
    show_settings = argument == '--show-settings'
    first = merge(2, 1, show_settings)
    if (argc > first) error stop 'Usage: ./test [--show-settings] [run.nml] or ./test --help'
    select case (argument)
    case ('--help', '-h')
      print '(A)', './test [run.nml]                 Run with test.f90 defaults and optional overrides', &
                   './test v2_reference.nml          Use v2 steps and the full spectrum', &
                   './test --show-settings [run.nml] Show settings only', &
                   './test --check-inputs            Check initial rates and budgets only', &
                   './test --check-last              Re-evaluate the last saved '//profile_file//' state only'
      stop
    case ('--check-inputs')
      call patmo_init()
      call check_inputs()
      stop
    case ('--check-last')
      call patmo_init()
      call check_last_profile()
      stop
    end select

    if (argc == first) then
      call get_command_argument(first, argument, status=ios)
      if (ios /= 0 .or. len_trim(argument) == 0) error stop 'Expected a namelist path'
      open(newunit=unit, file=argument, status='old', action='read', iostat=ios, iomsg=message)
      if (ios /= 0) error stop 'Cannot open Mars run file: '//trim(message)
      read(unit, nml=mars_run, iostat=ios, iomsg=message)
      if (ios /= 0) error stop 'Invalid &mars_run namelist: '//trim(message)
      close(unit)
    end if

    ! Workbook maxPhotoStep_s remains the v2 reference interval. A namelist
    ! override is a hard cap even in adaptive mode.
    if (max_photo_step_s == unset) max_photo_step_s=merge(secondsPerSol,max_photo_step,adaptive_photo)
    if (.not.all(ieee_is_finite([photo_change_limit,spectrum_tolerance])) .or. &
        min(photo_change_limit,spectrum_tolerance)<=0d0 .or. max(photo_change_limit,spectrum_tolerance)>=1d0) &
         error stop 'Require 0 < photo_change_limit and spectrum_tolerance < 1'
    ! Older run files and short diagnostics can still use seconds.
    if (end_time_yr /= unset .and. end_time_s /= unset) error stop 'Choose only one of end_time_yr and end_time_s'
    if (end_time_yr /= unset) duration_s = end_time_yr * secondsPerEarthYear
    if (end_time_s /= unset) duration_s = end_time_s
    if (.not. all(ieee_is_finite([duration_s, output_interval_s, initial_step_s, max_photo_step_s]))) &
         error stop 'Run times must be finite'
    if (duration_s < 0d0 .or. output_interval_s <= 0d0 .or. initial_step_s <= 0d0 .or. max_photo_step_s < initial_step_s) &
         error stop 'Require end time >= 0, output interval > 0 and 0 < initial step <= maximum photo step'
    if (.not. ieee_is_finite(steady_fraction_per_sol) .or. steady_fraction_per_sol < 0d0) &
         error stop 'Steady tendency threshold must be finite and nonnegative'
    if (steady_outputs < 1 .or. step_growth < 1d0) error stop 'Require steady_outputs >= 1 and step_growth >= 1'

    speciesNames = getSpeciesNames()
    call select_species(output_species)
    if (show_settings) then
      print '(A,G0.9)', 'tend [Earth years] = ', duration_s/secondsPerEarthYear
      print '(A,G0.9)', 'output interval [sol] = ', output_interval_s/secondsPerSol
      print '(A,2ES16.8)', 'tend, output_dt [s] = ', duration_s, output_interval_s
      print '(A,2ES16.8)', 'dt, max_photo_step_s [s] = ', initial_step_s, max_photo_step_s
      print '(A,L1,A,L1)', 'adaptive_photo = ',adaptive_photo,', reduced_spectrum = ',reduced_spectrum
      print '(A,3(1X,ES12.4))', 'Reference step [s], J change limit, spectral tolerance:', &
           max_photo_step, photo_change_limit, spectrum_tolerance
      print '(A,L1,A,ES12.4,A,I0)', 'stop_at_steady = ', stop_at_steady, ', threshold [1/sol] = ', &
            steady_fraction_per_sol, ', consecutive outputs = ', steady_outputs
      print '(A,F8.3)', 'step_growth = ', step_growth
      call write_species_header(output_unit, 'CSV species')
      print '(A,4(1X,L1))', 'Write profiles, boundary, reactions, columns =', &
            write_profiles, write_boundary, write_reactions, write_columns
      print '(A,5(1X,L1))', 'Write hydro, species, J, opacity, transport =', &
            write_hydro, write_species, write_j, write_opacity, write_transport
      print '(A,I0,A,I0,A,I0)', 'Layers = ', cellsNumber, ', species = ', chemSpeciesNumber, ', bins = ', photoBinsNumber
      print '(A,2ES14.6)', 'DLSODES rtol, atol = ', solver_rtol, solver_atol
      print '(A,2ES14.6)', 'cos(SZA), diurnal factor = ', solar_mu, toa_factor
      print '(A,2ES14.6)', 'O3, H2O2 deposition [cm/s] = ', vdep_O3, vdep_H2O2
      stop
    end if
  end subroutine patmo_readRunOptions

  subroutine select_species(names)
    character(len=*), intent(in) :: names(:)
    integer :: i, k, s
    logical :: seen(chemSpeciesNumber)

    if (any(names /= '')) then
      allocate(selected(count(names /= '')))
      k = 0
      do i = 1, size(names)
        if (names(i) == '') cycle
        s = findloc(speciesNames(:chemSpeciesNumber), names(i), dim=1)
        if (s == 0) error stop 'Unknown Mars output species: '//trim(names(i))
        k = k + 1
        selected(k) = s
      end do
    else if (size(species_to_output) > 0) then
      selected = species_to_output
    else
      selected = [(i, i=1,chemSpeciesNumber)]
    end if

    seen = .false.
    do k = 1, size(selected)
      s = selected(k)
      if (s < 1 .or. s > chemSpeciesNumber) error stop 'Invalid Mars output species index'
      if (seen(s)) error stop 'Repeated Mars output species: '//trim(speciesNames(s))
      seen(s) = .true.
    end do
  end subroutine select_species

  ! Time series. Headers and data use the same selected species indices.
  subroutine patmo_openHistory()

    if (write_profiles) then
      open(newunit=profile_unit, file=profile_file, status='replace', action='write')
      write(profile_unit,'(A)') profile_header()
    end if
    if (write_boundary) then
      open(newunit=budget_unit, file='mars_boundary_fluxes.dat', status='replace', action='write')
      write(budget_unit,'(A)') '# time_s species lower_upward upper_upward imposed_reservoir_source [molecule cm-2 s-1]'
    end if
    if (write_reactions) then
      open(newunit=rate_unit, file='mars_reaction_columns.dat', status='replace', action='write')
      write(rate_unit,'(A)') '# time_s reaction_index column_reaction_rate [reaction events cm-2 s-1]'
    end if
    if (write_columns) then
      open(newunit=column_unit, file='mars_species_columns.csv', status='replace', action='write')
      call write_species_header(column_unit, 'time_s')
      open(newunit=element_unit, file='mars_element_columns.csv', status='replace', action='write')
      write(element_unit,'(A)') 'time_s,column_mass_g_cm-2,C_atoms_cm-2,H_atoms_cm-2,O_atoms_cm-2,N_atoms_cm-2,Ar_atoms_cm-2'
    end if
  end subroutine patmo_openHistory

  function profile_header() result(header)
    character(len=:), allocatable :: header
    integer :: i
    header = '# time_s altitude_km temperature_K total_cm-3'
    do i = 1, chemSpeciesNumber
      header = header//' '//trim(speciesNames(i))
    end do
  end function profile_header

  subroutine write_species_header(unit, coordinates)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: coordinates
    integer :: k
    write(unit,'(A)',advance='no') coordinates
    do k = 1, size(selected)
      write(unit,'(2A)',advance='no') ',', trim(speciesNames(selected(k)))
    end do
    write(unit,'(A)') ''
  end subroutine write_species_header

  subroutine patmo_dumpHistory(time, max_trend)
    real*8, intent(in) :: time
    real*8, intent(out) :: max_trend
    real*8 :: column(chemSpeciesNumber), flux
    integer :: i, j

    ! Refresh rates and fluxes even when all time series are disabled.
    call evaluate_state(time, max_trend, .true.)
    if (write_profiles) then
      do j = 1, cellsNumber
        write(profile_unit,*) time, height(j)/1d5, TgasAll(j), ntotAll(j), nall(j,1:chemSpeciesNumber)
      end do
      write(profile_unit,*)
      flush(profile_unit)
    end if
    if (write_boundary) then
      do i = 1, chemSpeciesNumber
        write(budget_unit,*) time, trim(speciesNames(i)), lowerFlux(i), upperFlux(i), reservoirFlux(i)
      end do
      flush(budget_unit)
    end if
    if (write_reactions) then
      do i = 1, reactionsNumber
        flux = sum(krate(:,i)*nall(:,indexReactants1(i))*nall(:,indexReactants2(i))*nall(:,indexReactants3(i))*gridSpace)
        write(rate_unit,*) time, i, flux
      end do
      flush(rate_unit)
    end if
    if (write_columns) then
      column = matmul(gridSpace, nall(:,:chemSpeciesNumber))
      write(column_unit,'(*(es24.16e3,:,","))') time, column(selected)
      write(element_unit,'(*(es24.16e3,:,","))') time, dot_product(mass(:chemSpeciesNumber),column), matmul(atoms,column)
      flush(column_unit)
      flush(element_unit)
    end if
  end subroutine patmo_dumpHistory

  subroutine patmo_closeHistory()
    if (write_profiles)  close(profile_unit)
    if (write_boundary)  close(budget_unit)
    if (write_reactions) close(rate_unit)
    if (write_columns) then
      close(column_unit)
      close(element_unit)
    end if
  end subroutine patmo_closeHistory

  ! Initial and final profiles. Pressure is diagnosed from n*k*T.
  subroutine patmo_dumpHydrostaticProfile(filename, time)
    character(len=*), intent(in) :: filename
    real*8, intent(in) :: time
    integer :: unit, j
    real*8 :: total
    open(newunit=unit, file=filename, status='replace', action='write')
    write(unit,'(A)') '# time_s altitude_km pressure_Pa temperature_K total_cm-3 Kzz_cm2_s gravity_cm_s-2'
    do j = 1, cellsNumber
      total = sum(nall(j,:chemSpeciesNumber))
      write(unit,'(*(es24.16e3,1x))') time, height(j)/1d5, total*kb*TgasAll(j)/10d0, TgasAll(j), total, eddyKzz(j), gravityAll(j)
    end do
    close(unit)
  end subroutine patmo_dumpHydrostaticProfile

  subroutine patmo_dumpSpeciesCsv(filename, time, mixing_ratio)
    character(len=*), intent(in) :: filename
    real*8, intent(in) :: time
    logical, intent(in) :: mixing_ratio
    integer :: unit, j
    real*8 :: values(size(selected))

    open(newunit=unit, file=filename, status='replace', action='write')
    call write_species_header(unit, 'time_s,altitude_km')
    do j = 1, cellsNumber
      values = nall(j,selected)
      if (mixing_ratio) values = values/sum(nall(j,:chemSpeciesNumber))
      write(unit,'(*(es24.16e3,:,","))') time, height(j)/1d5, values
    end do
    close(unit)
  end subroutine patmo_dumpSpeciesCsv

  subroutine patmo_dumpJValue(filename, time)
    character(len=*), intent(in) :: filename
    real*8, intent(in) :: time
    integer :: unit, r, j

    open(newunit=unit, file=filename, status='replace', action='write')
    write(unit,'(A)',advance='no') '# time_s altitude_km'
    do r = 1, photoReactionsNumber
      write(unit,'(A,I0,A,I0,A)',advance='no') ' J', r, '_R', chemReactionsNumber+r, '_s-1'
    end do
    write(unit,'(A)') ''
    do j = 1, cellsNumber
      write(unit,'(*(es24.16e3,1x))') time, height(j)/1d5, krate(j,chemReactionsNumber+1:chemReactionsNumber+photoReactionsNumber)
    end do
    close(unit)
  end subroutine patmo_dumpJValue

  subroutine patmo_dumpOpacity(filename, time)
    character(len=*), intent(in) :: filename
    real*8, intent(in) :: time
    integer :: unit, j, b
    real*8, allocatable :: tau(:,:), transmission(:,:)

    allocate(tau(photoBinsNumber,cellsNumber), transmission(photoBinsNumber,cellsNumber))
    call update_photolysis(tau, transmission)
    open(newunit=unit, file=filename, status='replace', action='write')
    write(unit,'(A)') '# time_s altitude_km wavelength_nm mean_vertical_tau direct_transmission'
    do j = 1, cellsNumber
      do b = 1, photoBinsNumber
        write(unit,'(*(es24.16e3,1x))') time, height(j)/1d5, wavelength(b), tau(b,j), transmission(b,j)
      end do
    end do
    close(unit)
  end subroutine patmo_dumpOpacity

  subroutine patmo_dumpAllDiffusionToFile(filename, time)
    character(len=*), intent(in) :: filename
    real*8, intent(in) :: time
    integer :: unit, j
    real*8 :: face_flux(0:cellsNumber,chemSpeciesNumber), dn(cellsNumber,speciesNumber), z_face

    dn = 0d0
    call transport_rhs(max(nall,0d0), dn, face_flux)
    open(newunit=unit, file=filename, status='replace', action='write')
    call write_species_header(unit, 'time_s,face_altitude_km')
    z_face = height(1) - 0.5d0*gridSpace(1)
    write(unit,'(*(es24.16e3,:,","))') time, z_face/1d5, face_flux(0,selected)
    do j = 1, cellsNumber
      z_face = height(j) + 0.5d0*gridSpace(j)
      write(unit,'(*(es24.16e3,:,","))') time, z_face/1d5, face_flux(j,selected)
    end do
    close(unit)
  end subroutine patmo_dumpAllDiffusionToFile

  ! Diagnostics use the accepted state and freshly updated J, never an extra solver step.
  subroutine evaluate_state(time, max_trend, rates_ready)
    logical, intent(in) :: rates_ready
    real*8, intent(in) :: time
    real*8, intent(out) :: max_trend
    real*8 :: dy(neqAll), tendency(cellsNumber,speciesNumber), trend(cellsNumber)
    integer :: s, j

    if (.not.rates_ready) call update_photolysis()
    call fex(neqAll, time, reshape(nall,[neqAll]), dy)
    if (.not. all(ieee_is_finite(dy))) error stop 'Non-finite tendency at output time'
    tendency = reshape(dy, shape(tendency))
    max_trend = -1d0
    do s = 1, chemSpeciesNumber
      trend = abs(tendency(:,s))*secondsPerSol/max(abs(nall(:,s)), 1d-20*ntotAll, solver_atol)
      j = maxloc(trend, dim=1)
      if (trend(j) > max_trend) then
        max_trend = trend(j)
        limiting_cell = j
        limiting_species = s
      end if
    end do
  end subroutine evaluate_state

  subroutine report_state(time, max_trend)
    real*8, intent(in) :: time, max_trend
    real*8 :: pressure(cellsNumber), top_initial, escape, deposition
    integer :: inversions

    pressure = ntotAll*kb*TgasAll/10d0
    top_initial = sum(initial_n(cellsNumber,:chemSpeciesNumber))*kb*TgasAll(cellsNumber)/10d0
    inversions = count(pressure(2:) > pressure(:cellsNumber-1))
    escape = 0.5d0*upperFlux(patmo_idx_H) + upperFlux(patmo_idx_H2)
    deposition = -3d0*lowerFlux(patmo_idx_O3) - lowerFlux(patmo_idx_H2O2)
    print '(A,G0.9,A,ES14.6,A,ES14.6,A,A,A,F7.2,A)', 't [yr] = ', time/secondsPerEarthYear, &
          ' (',time,' s), max trend [1/sol] = ', max_trend, &
          ' for ', trim(speciesNames(limiting_species)), ' at ', height(limiting_cell)/1d5, ' km'
    print '(A,ES14.6)', 'Tendency threshold [1/sol] = ', steady_fraction_per_sol
    print '(A,2ES14.6)', 'Top pressure [Pa], ratio to initial = ', pressure(cellsNumber), pressure(cellsNumber)/top_initial
    if (inversions > 0) print '(A,I0,A)', 'WARNING: pressure increases upward at ', inversions, ' interfaces.'
    print '(A,3ES14.6)', 'H2 equivalents [cm-2 s-1], escape, deposition, dep minus esc = ', escape, deposition, deposition-escape
  end subroutine report_state

  ! Read only the full-gas history. A partial last time block is an error.
  subroutine check_last_profile()
    character(len=4096) :: line
    real*8 :: time, stamp, z, temp, total, values(chemSpeciesNumber), max_trend
    integer :: unit, ios, j, rows

    open(newunit=unit, file=profile_file, status='old', action='read', iostat=ios)
    if (ios /= 0) error stop 'Cannot open '//profile_file//' (requires write_profiles = .true.)'
    read(unit,'(A)',iostat=ios) line
    if (ios /= 0) error stop 'Empty or unreadable history'
    if (line /= profile_header()) error stop 'History header or species order does not match'
    rows = 0
    do
      read(unit,'(A)',iostat=ios) line
      if (is_iostat_end(ios)) exit
      if (ios /= 0) error stop 'Cannot read profile history'
      if (len_trim(line) == 0) cycle
      read(line,*,iostat=ios) stamp, z, temp, total, values
      if (ios /= 0) error stop 'Invalid history row'
      if (.not. all(ieee_is_finite([stamp,z,temp,total,values]))) error stop 'Non-finite history row'
      j = mod(rows,cellsNumber) + 1
      if (j == 1) time = stamp
      if (stamp /= time .or. abs(z-height(j)/1d5) > 1d-9 .or. abs(temp-TgasAll(j)) > 1d-9) &
           error stop 'History time, altitude or temperature does not match the current grid'
      if (total <= 0d0 .or. abs(sum(values)-total) > 1d-10*total) error stop 'Invalid total density in history'
      nall(j,:chemSpeciesNumber) = values
      rows = rows + 1
    end do
    close(unit)
    if (rows == 0 .or. mod(rows,cellsNumber) /= 0) error stop 'Empty or incomplete final profile'
    print '(A,I0,A)', 'Read ', rows/cellsNumber, ' profiles. Re-evaluating the last state with current model inputs.'
    call evaluate_state(time, max_trend, .false.)
    call report_state(time, max_trend)
  end subroutine check_last_profile

end program test
