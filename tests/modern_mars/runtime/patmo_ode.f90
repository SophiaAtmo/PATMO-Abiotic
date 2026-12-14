module patmo_ode
  use patmo_parameters
  use patmo_utils
  use patmo_rates
  implicit none
contains
  subroutine chemical_rhs(n,dn)
    real*8,intent(in) :: n(cellsNumber,speciesNumber)
    real*8,intent(out) :: dn(cellsNumber,speciesNumber)
    ntotAll=sum(n(:,1:chemSpeciesNumber),dim=2)
    call computeRates(TgasAll)
    dn=0d0
#PATMO_ODE
  end subroutine

  subroutine transport_rhs(n,dn,face_flux)
    real*8,intent(in) :: n(cellsNumber,speciesNumber)
    real*8,intent(inout) :: dn(cellsNumber,speciesNumber)
    real*8,optional,intent(out) :: face_flux(0:cellsNumber,chemSpeciesNumber)
    real*8 :: phi(0:cellsNumber),ng(cellsNumber),meanmass(cellsNumber)
    real*8 :: dist,temp,dens,mbar,grav,alpha
    real*8 :: k_face,d_face,dlnT,psi_eddy,psi_mol,phi_eddy,phi_mol
    integer :: i,j
    ng=sum(n(:,1:chemSpeciesNumber),dim=2)
    do j=1,cellsNumber
      meanmass(j)=sum(n(j,1:chemSpeciesNumber)*mass(1:chemSpeciesNumber))/ng(j)
    end do
    lowerFlux=0d0
    upperFlux=0d0
    lowerFlux(patmo_idx_O3)=-vdep_O3*n(1,patmo_idx_O3)
    lowerFlux(patmo_idx_H2O2)=-vdep_H2O2*n(1,patmo_idx_H2O2)
    do i=1,chemSpeciesNumber
      if(i==patmo_idx_H.or.i==patmo_idx_H2) then
        j=cellsNumber
        upperFlux(i)=binary_b(i,TgasAll(j))*n(j,i)/ng(j) &
          *max(0d0,meanmass(j)-mass(i))*gravityAll(j)/(kb*TgasAll(j))
      end if
      phi(0)=lowerFlux(i)
      phi(cellsNumber)=upperFlux(i)
      alpha=0d0
      if(i==patmo_idx_H.or.i==patmo_idx_H2) alpha=alpha_h
      do j=1,cellsNumber-1
        dist=height(j+1)-height(j)
        temp=.5d0*(TgasAll(j+1)+TgasAll(j))
        dens=.5d0*(ng(j+1)+ng(j))
        mbar=.5d0*(meanmass(j+1)+meanmass(j))
        grav=.5d0*(gravityAll(j+1)+gravityAll(j))
        ! Danielache et al. (2023), Eq. (7). Positive flux is upward.
        k_face = .5d0*(eddyKzz(j)+eddyKzz(j+1))
        d_face = binary_b(i,temp)/dens
        dlnT = log(TgasAll(j+1)/TgasAll(j))

        ! Dimensionless drift integrated between the two cell centres.
        psi_eddy = mbar*grav*dist/(kb*temp) + dlnT
        psi_mol  = mass(i)*grav*dist/(kb*temp) + (1d0+alpha)*dlnT
        phi_eddy = density_flux(n(j,i),n(j+1,i),k_face,dist,psi_eddy)
        phi_mol  = density_flux(n(j,i),n(j+1,i),d_face,dist,psi_mol)
        phi(j) = phi_eddy + phi_mol
      end do
      do j=1,cellsNumber
        dn(j,i)=dn(j,i)+(phi(j-1)-phi(j))/gridSpace(j)
      end do
      if(present(face_flux)) face_flux(:,i)=phi
    end do
  end subroutine

  ! Exponential fitting of -coef*(dn/dz + n*psi/dz) on one face.
  ! No log of a species density. At equilibrium n_hi = n_lo*exp(-psi).
  pure real*8 function density_flux(n_lo,n_hi,coef,dz,psi) result(flux)
    real*8,intent(in) :: n_lo,n_hi,coef,dz,psi
    real*8 :: q,ratio,weight
    q = abs(psi)
    ratio = exp(-q)
    if (q < 1d-4) then
      weight = 1d0 + q/2d0 + q*q/12d0
    else
      weight = q/(1d0-ratio)
    end if
    if (psi >= 0d0) then
      flux = (coef/dz)*weight*(ratio*n_lo-n_hi)
    else
      flux = (coef/dz)*weight*(n_lo-ratio*n_hi)
    end if
  end function density_flux

  subroutine constrain_rhs(dn)
    real*8,intent(inout) :: dn(cellsNumber,speciesNumber)
    integer :: i
    reservoirFlux=0d0
    ! Positive means material supplied by the imposed water/background reservoir.
    reservoirFlux(patmo_idx_H2O)=-sum(dn(:,patmo_idx_H2O)*gridSpace)
    dn(:,patmo_idx_H2O)=0d0
    do i=1,chemSpeciesNumber
      if(i==patmo_idx_CO2.or.i==patmo_idx_N2.or.i==patmo_idx_Ar) then
        reservoirFlux(i)=-dn(1,i)*gridSpace(1)
        dn(1,i)=0d0
      end if
    end do
  end subroutine

  subroutine fex(neq,tt,nin,dy)
    integer,intent(in) :: neq
    real*8,intent(in) :: tt,nin(neq)
    real*8,intent(out) :: dy(neq)
    real*8 :: n(cellsNumber,speciesNumber),dn(cellsNumber,speciesNumber)
    ! Clamp only trial values for non-negative rates. Accepted negative states
    ! are rejected in patmo_step rather than silently mass-corrected.
    n=max(reshape(nin,shape(n)),0d0)
    call chemical_rhs(n,dn)
    call transport_rhs(n,dn)
    call constrain_rhs(dn)
    dy=reshape(dn,[neq])
  end subroutine

  subroutine jac_unused(neq,t,y,j,ian,jan,pdj)
    integer :: neq,j,ian(*),jan(*)
    real*8 :: t,y(*),pdj(*)
    ! DLSODES MF=222 constructs its own sparse numerical Jacobian.
  end subroutine
end module patmo_ode
#IFPATMO_useHescape
#ENDIFPATMO
#IFPATMO_useAerosolformation
#ENDIFPATMO
#IFPATMO_useWaterRemoval
#ENDIFPATMO
