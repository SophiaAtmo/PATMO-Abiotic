module patmo_parameters
  use patmo_commons
  implicit none
  real*8 :: nall(cellsNumber,speciesNumber), initial_n(cellsNumber,speciesNumber)
  real*8 :: TgasAll(cellsNumber), ntotAll(cellsNumber), height(cellsNumber), gridSpace(cellsNumber)
  real*8 :: eddyKzz(cellsNumber), gravityAll(cellsNumber), krate(cellsNumber,reactionsNumber)
  integer :: spectralPoints, absorbingSpecies, opticalTemperatures
  integer,allocatable :: solarBin(:),opticalLevel(:),absorberIndex(:)
  real*8,allocatable :: photonWeight(:),absorption(:,:,:),photo_xs(:,:,:)
  real*8 :: photoFlux(photoBinsNumber), wavelength(photoBinsNumber), dlambda(photoBinsNumber)
  real*8 :: lowerFlux(chemSpeciesNumber), upperFlux(chemSpeciesNumber), reservoirFlux(chemSpeciesNumber)
  real*8 :: mass(speciesNumber), atoms(5,chemSpeciesNumber)
  character(len=50) :: speciesNames(speciesNumber)
  include 'case_parameters.inc'
end module patmo_parameters
