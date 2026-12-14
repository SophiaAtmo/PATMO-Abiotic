module patmo
  use, intrinsic :: ieee_arithmetic
  use patmo_parameters
  use patmo_utils
  use patmo_rates
  use patmo_photo
  use patmo_ode
  implicit none
contains
  ! Yuhi profile layout. The spreadsheet order is independent of reaction order.
  subroutine patmo_loadInitialProfile(filename)
    character(len=*), intent(in) :: filename
    character(len=50) :: fields(5), names(chemSpeciesNumber)
    integer :: u, ios, i, j, idx, nfields, ngases, column(chemSpeciesNumber)
    real*8 :: dummy, values(chemSpeciesNumber)

    open(newunit=u,file=filename,status='old',action='read')
    read(u,*,iostat=ios) nfields, ngases
    if (ios /= 0) error stop 'Missing profile dimensions'
    if (nfields /= 5 .or. ngases /= chemSpeciesNumber) error stop 'Wrong profile dimensions'
    read(u,*,iostat=ios) fields, names
    if (ios /= 0) error stop 'Missing profile header'
    if (any(fields /= [character(len=50) :: 'index','alt','dummy','Kzz','Tgas'])) &
         error stop 'Expected index alt dummy Kzz Tgas in profile.dat'
    do i=1,chemSpeciesNumber
      if (count(names == speciesNames(i)) /= 1) error stop 'Missing or repeated profile species: '//trim(speciesNames(i))
      column(i) = findloc(names, speciesNames(i), dim=1)
    end do
    do j=1,cellsNumber
      read(u,*,iostat=ios) idx, height(j), dummy, eddyKzz(j), TgasAll(j), values
      if (ios /= 0) error stop 'Incomplete profile.dat'
      if (idx /= j .or. dummy /= 0d0) error stop 'Invalid index or dummy in profile.dat'
      if (.not. all(ieee_is_finite([height(j),eddyKzz(j),TgasAll(j),values]))) error stop 'Non-finite profile'
      if (abs(height(j)-(j-0.5d0)*cell_width/1d5) > 1d-9 .or. eddyKzz(j) < 0d0 .or. TgasAll(j) <= 110d0 &
           .or. any(values < 0d0) .or. sum(values) <= 0d0) error stop 'Invalid layer in profile.dat'
      nall(j,1:chemSpeciesNumber) = values(column)
    end do
    read(u,*,iostat=ios) idx
    if (.not. is_iostat_end(ios)) error stop 'Extra data in profile.dat'
    close(u)
  end subroutine patmo_loadInitialProfile

  subroutine patmo_loadSolarFlux(filename)
    character(len=*), intent(in) :: filename
    integer :: u, ios, i
    real*8 :: extra

    ! File order is long to short wavelength. Optics use ascending wavelength.
    open(newunit=u,file=filename,status='old',action='read')
    dlambda = solar_width_nm
    do i=photoBinsNumber,1,-1
      read(u,*,iostat=ios) photoFlux(i)
      if (ios /= 0) error stop 'Expected one photon flux per bin in solar_flux.txt'
      if (.not. ieee_is_finite(photoFlux(i)) .or. photoFlux(i)<0d0) error stop 'Invalid solar photon flux'
      wavelength(i) = solar_min_nm + (i-0.5d0)*solar_width_nm
    end do
    read(u,*,iostat=ios) extra
    if (.not. is_iostat_end(ios)) error stop 'Extra data in solar_flux.txt'
    close(u)
  end subroutine patmo_loadSolarFlux

  subroutine patmo_init()
    integer :: i,u,dims(7),it
    real*8 :: weightSum(photoBinsNumber)
    full_calls=0
    reduced_calls=0
    reduced_points=0
    nall=0d0
    krate=0d0
    mass=getSpeciesMass()
    speciesNames=getSpeciesNames()
    call patmo_loadInitialProfile('profile.dat')
    height=height*1d5
    gridSpace=cell_width
    gravityAll=surface_g*(planet_radius/(planet_radius+height))**2
    nall(:,positionTgas)=TgasAll
    nall(:,positionDummy)=1d0
    initial_n=nall
    ntotAll=sum(nall(:,1:chemSpeciesNumber),dim=2)
    call patmo_loadSolarFlux('solar_flux.txt')
    open(newunit=u,file='photolysis.bin',status='old',access='stream',form='unformatted',convert='little_endian')
    read(u) dims
    if(any(dims([1,2,4,5])/=[2,photoBinsNumber,photoReactionsNumber,cellsNumber])) error stop 'Optics format or dimensions mismatch'
    spectralPoints=dims(3)
    absorbingSpecies=dims(6)
    opticalTemperatures=dims(7)
    if(spectralPoints<photoBinsNumber.or.absorbingSpecies<1.or.absorbingSpecies>chemSpeciesNumber.or. &
        opticalTemperatures<1.or.opticalTemperatures>cellsNumber) error stop 'Invalid quadrature dimensions'
    if(allocated(solarBin)) deallocate(solarBin,opticalLevel,absorberIndex,photonWeight,absorption,photo_xs)
    allocate(solarBin(spectralPoints),opticalLevel(cellsNumber),absorberIndex(absorbingSpecies),photonWeight(spectralPoints))
    allocate(absorption(spectralPoints,absorbingSpecies,opticalTemperatures),photo_xs(spectralPoints,photoReactionsNumber,opticalTemperatures))
    read(u) solarBin,opticalLevel,absorberIndex,photonWeight
    if(any(solarBin<1.or.solarBin>photoBinsNumber).or.any(opticalLevel<1.or.opticalLevel>opticalTemperatures).or. &
        any(absorberIndex<1.or.absorberIndex>chemSpeciesNumber)) error stop 'Invalid optical lookup index'
    if(any(.not.ieee_is_finite(photonWeight)).or.any(photonWeight<0d0)) error stop 'Invalid solar photon weights'
    weightSum=0d0
    do i=1,spectralPoints
      weightSum(solarBin(i))=weightSum(solarBin(i))+photonWeight(i)
    end do
    if(maxval(abs(weightSum-1d0))>1d-11) error stop 'Photons not conserved per solar bin'
    do it=1,opticalTemperatures
      read(u) absorption(:,:,it),photo_xs(:,:,it)
    end do
    close(u)
    open(newunit=u,file='elements.dat',status='old',action='read')
    do i=1,chemSpeciesNumber
      read(u,*) atoms(:,i)
    end do
    close(u)
    call computeRates(TgasAll)
    call update_photolysis()
    if(any(.not.ieee_is_finite(krate)).or.any(krate<0d0)) error stop 'Invalid initial rates'
  end subroutine

  subroutine patmo_step(dt)
    real*8,intent(in) :: dt
    call update_photolysis()
    call integrate_chemistry(dt)
  end subroutine patmo_step

  ! For drivers that already have J at the start of the interval.
  subroutine integrate_chemistry(dt,accepted)
    real*8,intent(in) :: dt
    logical,optional,intent(out) :: accepted
    integer,parameter :: lrw=max(200000,1000*neqAll),liw=30
    real*8,allocatable :: work(:)
    real*8 :: y(neqAll),time
    integer :: iw(liw),state,neq(1),i
    allocate(work(lrw))
    y=reshape(nall,[neqAll])
    work=0d0
    iw=0
    iw(6)=20000
    state=1
    time=0d0
    neq=neqAll
    call dlsodes(fex,neq,y,time,dt,1,solver_rtol,solver_atol,1,state,1,work,lrw,iw,liw,jac_unused,222)
    ! A failed extended trial can be retried with the v2 interval.
    if (present(accepted)) then
      accepted=.false.
      if (state/=2 .or. any(.not.ieee_is_finite(y))) return
      if (minval(y(1:cellsNumber*chemSpeciesNumber)) < -10d0*solver_atol) return
      accepted=.true.
    end if
    if(state/=2) then
      print *, 'DLSODES failed, ISTATE=',state,' time=',time,' requested dt=',dt
      error stop 'Integration stopped; no convergence claimed'
    end if
    nall=reshape(y,shape(nall))
    if(any(.not.ieee_is_finite(nall))) error stop 'Non-finite solution'
    if(minval(nall(:,1:chemSpeciesNumber)) < -10d0*solver_atol) error stop 'Negative density exceeds absolute tolerance'
    ! Negatives within roundoff/tolerance remain visible in output and diagnostics.
    ! They are not silently clipped from the accepted solution.
    deallocate(work)
  end subroutine

  subroutine check_inputs()
    real*8 :: dy(neqAll),dn(cellsNumber,speciesNumber),element_rate(5),boundary(5)
    real*8 :: chemical(cellsNumber,speciesNumber),err,scale,flux,throughput
    real*8 :: expected(cellsNumber,photoReactionsNumber),transport(cellsNumber,speciesNumber),column
    integer :: i,j,u
    open(newunit=u,file='expected_photorates.dat',status='old',action='read')
    do j=1,cellsNumber
      read(u,*) expected(j,:)
    end do
    close(u)
    err=maxval(abs(krate(:,chemReactionsNumber+1:)-expected)/max(abs(expected),1d-100))
    if(err>1d-11) error stop 'Fortran photolysis disagrees with independent quadrature'
    print '(A,ES12.4)', 'Photolysis relative discrepancy: ',err
    ! Exercise all thermal pathways, including radicals absent initially.
    do i=1,chemSpeciesNumber
      nall(:,i)=max(initial_n(:,i),1d-10*ntotAll)
    end do
    call update_photolysis()
    call chemical_rhs(nall,chemical)
    throughput=0d0
    do i=1,reactionsNumber
      flux=sum(abs(krate(:,i)*nall(:,indexReactants1(i))*nall(:,indexReactants2(i))*nall(:,indexReactants3(i))*gridSpace))
      throughput=throughput+flux*6d0
    end do
    element_rate=0d0
    do i=1,chemSpeciesNumber
      element_rate=element_rate+atoms(:,i)*sum(chemical(:,i)*gridSpace)
    end do
    if(maxval(abs(element_rate))>max(1d-8,throughput*1d-10)) error stop 'Chemical elemental budget failed'
    transport=0d0
    call transport_rhs(nall,transport)
    do i=1,chemSpeciesNumber
      column=sum(transport(:,i)*gridSpace)
      scale=max(1d0,sum(abs(transport(:,i))*gridSpace),abs(lowerFlux(i)),abs(upperFlux(i)))
      if(abs(column-lowerFlux(i)+upperFlux(i))/scale>1d-11) error stop 'Transport flux conservation failed'
    end do
    call fex(neqAll,0d0,reshape(nall,[neqAll]),dy)
    dn=reshape(dy,shape(dn))
    element_rate=0d0
    boundary=0d0
    do i=1,chemSpeciesNumber
      element_rate=element_rate+atoms(:,i)*sum(dn(:,i)*gridSpace)
      boundary=boundary+atoms(:,i)*(lowerFlux(i)-upperFlux(i)+reservoirFlux(i))
    end do
    scale=max(1d0,throughput,maxval(abs(boundary)))
    err=maxval(abs(element_rate-boundary))/scale
    if(err>1d-10.or.any(.not.ieee_is_finite(dy))) error stop 'Column RHS budget failed'
    print '(A,I0,A,I0,A,I0,A)', 'Input check: ',chemSpeciesNumber,' species, ',chemReactionsNumber,' thermal, ',photoReactionsNumber,' photolysis'
    print '(A,ES12.4)', 'CO2 molecular mass [u]: ',mass(patmo_idx_CO2)/amu
    print '(A,ES12.4)', 'Maximum normalized elemental budget residual: ',err
    print *, 'Input/rate/RHS checks only. No integration was performed.'
    nall=initial_n
    ntotAll=sum(nall(:,1:chemSpeciesNumber),dim=2)
    call computeRates(TgasAll)
    call update_photolysis()
  end subroutine
end module patmo
