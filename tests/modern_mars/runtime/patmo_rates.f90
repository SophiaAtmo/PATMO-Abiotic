module patmo_rates
  implicit none
contains
  ! Same reduced pressure in the Lindemann denominator and broadening term.
  function falloff(k0,kinf,density) result(k)
    real*8,intent(in) :: k0,kinf,density
    real*8 :: k,pr
    pr = max(k0*density/kinf,1d-300)
    k = k0*density/(1d0+pr)*.6d0**(1d0/(1d0+log10(pr)**2))
  end function

  function chemact(k0,kinf,density) result(k)
    real*8,intent(in) :: k0,kinf,density
    real*8 :: k,pr
    ! k0: cm3 molecule-1 s-1; kinf: s-1; Pr dimensionless.
    pr = max(k0*density/kinf,1d-300)
    k = k0/(1d0+pr)*.6d0**(1d0/(1d0+log10(pr)**2))
  end function

  subroutine computeRates(inTgas)
    use patmo_parameters
    real*8,intent(in) :: inTgas(cellsNumber)
    real*8 :: T,Tgas,invT
    integer :: icell
#IFPATMO_has3body
#ENDIFPATMO
    do icell=1,cellsNumber
      Tgas=inTgas(icell)
      T=Tgas
      invT=1d0/T
#PATMO_rates
    end do
  end subroutine
end module patmo_rates
