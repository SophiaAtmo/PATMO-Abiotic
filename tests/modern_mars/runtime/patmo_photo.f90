module patmo_photo
  use patmo_parameters
  implicit none
  ! Full-resolution optical data always remain available for checks and output.
  integer :: reduced_points = 0, full_calls = 0, reduced_calls = 0
  real*8, allocatable, private :: group_flux(:), group_abs(:,:,:), group_xs(:,:,:)
contains
  subroutine update_photolysis(bin_tau,bin_transmission)
    real*8,optional,intent(out) :: bin_tau(photoBinsNumber,cellsNumber),bin_transmission(photoBinsNumber,cellsNumber)
    real*8 :: incident(spectralPoints)
    incident=toa_factor*photoFlux(solarBin)*dlambda(solarBin)*photonWeight
    call integrate_spectrum(spectralPoints,incident,absorption,photo_xs, &
         krate(:,chemReactionsNumber+1:),bin_tau,bin_transmission)
    full_calls = full_calls+1
  end subroutine

  ! Use one quadrature implementation for both grids. Only the unmodified full
  ! grid is allowed to populate optical-depth and transmission diagnostics.
  subroutine integrate_spectrum(nq,incident,abs_xs,diss_xs,rates,bin_tau,bin_transmission)
    integer,intent(in) :: nq
    real*8,intent(in) :: incident(nq),abs_xs(nq,absorbingSpecies,opticalTemperatures)
    real*8,intent(in) :: diss_xs(nq,photoReactionsNumber,opticalTemperatures)
    real*8,intent(out) :: rates(cellsNumber,photoReactionsNumber)
    real*8,optional,intent(out) :: bin_tau(photoBinsNumber,cellsNumber),bin_transmission(photoBinsNumber,cellsNumber)
    real*8 :: above(nq),layer(nq),atten(nq),tau(nq)
    integer :: i,j,it,q,b
    above=0d0
    do j=cellsNumber,1,-1
      layer=0d0
      it=opticalLevel(j)
      do i=1,absorbingSpecies
        layer=layer+abs_xs(:,i,it)*max(nall(j,absorberIndex(i)),0d0)*gridSpace(j)
      end do
      tau=above+.5d0*layer
      atten=exp(-min(700d0,tau/solar_mu))
      if(present(bin_tau)) then
        bin_tau(:,j)=0d0
        do q=1,nq
          b=solarBin(q)
          bin_tau(b,j)=bin_tau(b,j)+photonWeight(q)*tau(q)
        end do
      end if
      if(present(bin_transmission)) then
        bin_transmission(:,j)=0d0
        do q=1,nq
          b=solarBin(q)
          bin_transmission(b,j)=bin_transmission(b,j)+photonWeight(q)*atten(q)
        end do
      end if
      atten=incident*atten
      do i=1,photoReactionsNumber
        rates(j,i)=sum(diss_xs(:,i,it)*atten)
      end do
      above=above+layer
    end do
  end subroutine integrate_spectrum

  subroutine prepare_reduced_spectrum()
    ! Adjacent samples in the dense UV interval share a photon-weighted
    ! cross section. Never cross a solar-bin edge or group Lyman alpha.
    integer, parameter :: group_size = 8
    integer :: q, last, k, b, it, i
    integer :: first(spectralPoints+1)
    real*8 :: flux(spectralPoints), fraction(spectralPoints), total
    if (allocated(group_flux)) deallocate(group_flux,group_abs,group_xs)
    flux=toa_factor*photoFlux(solarBin)*dlambda(solarBin)*photonWeight
    q=1
    reduced_points=0
    do while (q<=spectralPoints)
      reduced_points=reduced_points+1
      first(reduced_points)=q
      b=solarBin(q)
      last=q
      if (wavelength(b)>=175d0 .and. wavelength(b)<205d0) then
        do while (last<min(q+group_size-1,spectralPoints))
          if (solarBin(last+1)/=b) exit
          last=last+1
        end do
      end if
      total=sum(photonWeight(q:last))
      fraction(q:last)=0d0
      if (total>0d0) fraction(q:last)=photonWeight(q:last)/total
      q=last+1
    end do
    first(reduced_points+1)=spectralPoints+1
    allocate(group_flux(reduced_points),group_abs(reduced_points,absorbingSpecies,opticalTemperatures), &
         group_xs(reduced_points,photoReactionsNumber,opticalTemperatures))
    do k=1,reduced_points
      group_flux(k)=sum(flux(first(k):first(k+1)-1))
    end do
    if (abs(sum(group_flux)-sum(flux))>1d-12*sum(flux)) error stop 'Grouped solar flux mismatch'
    do it=1,opticalTemperatures
      do i=1,absorbingSpecies
        do k=1,reduced_points
          q=first(k)
          last=first(k+1)-1
          group_abs(k,i,it)=dot_product(fraction(q:last),absorption(q:last,i,it))
        end do
      end do
      do i=1,photoReactionsNumber
        do k=1,reduced_points
          q=first(k)
          last=first(k+1)-1
          group_xs(k,i,it)=dot_product(fraction(q:last),photo_xs(q:last,i,it))
        end do
      end do
    end do
  end subroutine prepare_reduced_spectrum

  subroutine reduced_photolysis(rates)
    real*8,intent(out) :: rates(cellsNumber,photoReactionsNumber)
    call integrate_spectrum(reduced_points,group_flux,group_abs,group_xs,rates)
    reduced_calls=reduced_calls+1
  end subroutine reduced_photolysis
end module patmo_photo
