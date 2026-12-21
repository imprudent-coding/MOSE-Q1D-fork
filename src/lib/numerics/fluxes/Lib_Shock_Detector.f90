!> Pressure sensors of a cell from its two neighbours, used by the Riemann solvers that switch their dissipation at shocks
module MOSE_Q1D_Lib_Shock_Detector
  use iso_fortran_env, only: I4 => int32, R8 => real64
  implicit none
  private
  public :: SD_Tramel, SD_Chen

  real(R8), parameter :: DELTA = 20._R8

contains

  !> Jameson-type sensor: 1 in smooth flow, 0 at a shock
  pure real(R8) function SD_Tramel ( pm, p, pp ) result(beta)
    implicit none
    real(R8), intent(in) :: pm, p, pp   !< Pressures of the cell before, of the cell and of the cell after
    real(R8) :: sw, phi

    sw = abs( (pp - 2._R8*p + pm) / (pp + 2._R8*p + pm) )
    beta = 0._R8
    if (sw < 1._R8/DELTA) then
      phi = max(sw/DELTA, 0._R8)
      beta = 1._R8 - tanh(10._R8*phi*phi*phi)
    end if

  end function SD_Tramel


  !> Pressure-ratio indicator of Chen et al. (2020), in (0, 1]: 1 in smooth flow, towards 0 at a strong pressure jump
  pure real(R8) function SD_Chen ( pm, p, pp ) result(h)
    implicit none
    real(R8), intent(in) :: pm, p, pp

    h = min( min(p, pm)/max(p, pm), min(p, pp)/max(p, pp) )

  end function SD_Chen

end module MOSE_Q1D_Lib_Shock_Detector
