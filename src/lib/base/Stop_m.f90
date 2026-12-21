module MOSE_Q1D_Stop_m
  use iso_fortran_env, only: output_unit
  implicit none
  private
  public :: Stop_All

contains

  !> Stops the run with a message and exit status 1
  subroutine Stop_All(message)
    implicit none
    character(len=*), intent(in) :: message

    write(output_unit,'(A)') trim(message)
    flush(output_unit)
    stop 1, quiet=.true.

  end subroutine Stop_All

end module MOSE_Q1D_Stop_m
