module MOSE_Q1D_Mod_Timers
  use iso_fortran_env, only: int64, R8 => real64
  implicit none
  private
  public :: Wall_Clock

contains

  !> Wall clock time [s]
  real(R8) function Wall_Clock()
    implicit none
    integer(int64) :: count, rate

    call system_clock(count, rate)
    Wall_Clock = real(count, R8) / real(rate, R8)

  end function Wall_Clock

end module MOSE_Q1D_Mod_Timers
