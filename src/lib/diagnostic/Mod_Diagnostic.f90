module MOSE_Q1D_Mod_Diagnostic
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use MOSE_Q1D_Advanced_Types_m
  use MOSE_Q1D_Global_m
  implicit none
  private
  public :: Compute_Residual_Norm

contains

  !> L2 norms, over all cells, of the change of the density, velocity and pressure in the last step
  subroutine Compute_Residual_Norm ( domain, total )
    implicit none
    type(MOSE_Q1D_domain_type), intent(in) :: domain
    real(R8), intent(out) :: total(3)
    integer :: b, i

    total = 0._R8
    do b = 1, domain%nb
      associate( blk => domain%blk(b) )
        do i = 1, blk%ni
          total(1) = total(1) + sum(blk%P(1:nsc,i) - blk%PO(1:nsc,i))**2   ! change of rho
          total(2) = total(2) + (blk%P(nu,i) - blk%PO(nu,i))**2
          total(3) = total(3) + (blk%P(np,i) - blk%PO(np,i))**2
        end do
      end associate
    end do
    total = sqrt(total)

  end subroutine Compute_Residual_Norm

end module MOSE_Q1D_Mod_Diagnostic
