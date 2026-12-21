module MOSE_Q1D_Global_m
  use MOSE_Q1D_Parameters_m
  implicit none

  character(len=clen) :: MOSE_Q1D_phase_prefix = ''

  integer :: nsc      !< Number of species
  integer :: nu       !< Velocity/momentum index in the primitive and residual vectors
  integer :: np       !< Pressure/energy index in the primitive and residual vectors
  integer :: nprim    !< Number of primitive variables: rho_s(1:nsc), u, p
  integer, parameter :: gc = 2   !< Ghost cells

end module MOSE_Q1D_Global_m
