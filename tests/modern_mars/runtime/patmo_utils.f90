module patmo_utils
  use patmo_commons
  implicit none
contains
  function getSpeciesMass()
    real*8 :: getSpeciesMass(speciesNumber)
    getSpeciesMass = 0d0
#PATMO_mass
  end function

  function getSpeciesNames()
    character(len=50) :: getSpeciesNames(speciesNumber)
    getSpeciesNames = ''
#PATMO_speciesNames
  end function

  ! Binary diffusion parameter b=D*n (cm-1 s-1), adapted from Chaffin.
  function binary_b(i,t) result(b)
    integer,intent(in) :: i
    real*8,intent(in) :: t
    real*8 :: b
    b = 1d17*t**.75d0
    if(i==patmo_idx_H) b = 8.4d17*t**.597d0
    if(i==patmo_idx_H2) b = 2.23d17*t**.75d0
  end function
end module patmo_utils
