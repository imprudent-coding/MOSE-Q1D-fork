module MOSE_Q1D_Mod_dt
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use MOSE_Q1D_Advanced_Types_m
  use MOSE_Q1D_Global_m
  implicit none
  private
  public :: Compute_dt, Set_Global_dt

contains

  !> Time step of every cell from the CFL number, and the smallest of them
  subroutine Compute_dt ( domain, cfl, rampa_iter )
    use FLINT_Lib_Thermodynamic, only: co_rotot_Rtot, f_ss
    implicit none
    type(MOSE_Q1D_domain_type), intent(inout) :: domain
    real(R8), intent(in) :: cfl
    integer,  intent(in) :: rampa_iter
    integer  :: b, i
    real(R8) :: rho, Rgas, dt, dtmin

    dtmin = huge(1._R8)
    do b = 1, domain%nb
      associate( blk => domain%blk(b) )
        !$omp parallel do default(shared) private(i, rho, Rgas, dt) reduction(min:dtmin)
        do i = 1, blk%ni
          call co_rotot_Rtot ( blk%P(1:nsc,i), rho, Rgas )
          dt = cfl * blk%dl(i) / ( abs(blk%P(nu,i)) + f_ss ( blk%P(1:nsc,i), blk%P(np,i), rho, Rgas ) )
          if ( domain%iter < rampa_iter ) dt = dt * domain%iter / rampa_iter
          blk%dtlocal(i) = dt
          dtmin = min( dtmin, dt )
        end do
        !$omp end parallel do
      end associate
    end do
    domain%dtglobal = dtmin

  end subroutine Compute_dt


  !> Time-accurate runs: every cell takes the global time step
  subroutine Set_Global_dt ( domain )
    implicit none
    type(MOSE_Q1D_domain_type), intent(inout) :: domain
    integer :: b

    do b = 1, domain%nb
      domain%blk(b)%dtlocal = domain%dtglobal
    end do

  end subroutine Set_Global_dt

end module MOSE_Q1D_Mod_dt
