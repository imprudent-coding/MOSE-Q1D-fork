!> Assigned state in time (410): the state of the cell across the face is read from a file, and the flux of the face is
!> that of the Riemann problem between it and the end cell, both reconstructed as across a block connection.
module MOSE_Q1D_Lib_BC_Fluxes_Profile
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use MOSE_Q1D_Advanced_Types_m
  use MOSE_Q1D_Global_m
  implicit none
  private
  public :: Fill_Ghost_Profile

contains

  !> Ghost cells of a 410 face: the state of the file at the time, linear between its instants
  subroutine Fill_Ghost_Profile ( blk, f, time )
    implicit none
    type(MOSE_Q1D_block_type), intent(inout) :: blk
    integer, intent(in)  :: f
    real(R8), intent(in) :: time
    real(R8) :: state(nprim), t, period, w
    integer  :: i, n, l, ig

    associate( bc => blk%bc(f) )
      n = size(bc%tab_time)
      t = time
      if (bc%periodic) then
        period = bc%tab_time(n) - bc%tab_time(1)
        if (period > 0._R8) t = bc%tab_time(1) + modulo(t - bc%tab_time(1), period)
      end if

      if (t <= bc%tab_time(1)) then
        state = bc%tab_prim(:,1)
      else if (t >= bc%tab_time(n)) then
        state = bc%tab_prim(:,n)
      else
        do i = 2, n
          if (t <= bc%tab_time(i)) exit
        end do
        w = 0._R8
        if (bc%tab_time(i) > bc%tab_time(i-1)) w = (t - bc%tab_time(i-1)) / (bc%tab_time(i) - bc%tab_time(i-1))
        state = (1._R8 - w) * bc%tab_prim(:,i-1) + w * bc%tab_prim(:,i)
      end if
    end associate

    do l = 1, gc
      ig = merge(1 - l, blk%ni + l, f == 1)
      blk%P(:,ig) = state
    end do

  end subroutine Fill_Ghost_Profile

end module MOSE_Q1D_Lib_BC_Fluxes_Profile
