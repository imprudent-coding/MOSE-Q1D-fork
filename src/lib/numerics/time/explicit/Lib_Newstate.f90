!> Update of the primitive variables of the cells in a Runge-Kutta stage, from the residual, in conservative variables
!> or in primitive variables (linearised)
module MOSE_Q1D_Lib_Newstate
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use MOSE_Q1D_Advanced_Types_m
  use MOSE_Q1D_Global_m
  implicit none
  private
  public :: Newstate

contains

  subroutine Newstate ( domain, irk )
    use MOSE_Q1D_Config_Types_m, only: obj_time_scheme, obj_chemistry
    implicit none
    type(MOSE_Q1D_domain_type), intent(inout) :: domain
    integer, intent(in) :: irk
    integer  :: b, i, n_rk
    real(R8) :: coeff
    logical  :: primitive

    n_rk = obj_time_scheme%n_RK
    primitive = trim(obj_time_scheme%integration_variables) == 'prim'

    do b = 1, domain%nb
      associate( blk => domain%blk(b) )
        !$omp parallel do default(shared) private(i, coeff) schedule(static)
        do i = 1, blk%ni
          coeff = blk%dtlocal(i) / blk%vol(i) * obj_chemistry%strangcoeff
          if (primitive) then
            call Update_Primitive ( blk%P(:,i), blk%PO(:,i), blk%r(:,i), coeff, irk, n_rk )
          else
            call Update_Conservative ( blk%P(:,i), blk%PO(:,i), blk%r(:,i), coeff, irk, n_rk )
          end if
          call Check_And_Fix_State ( blk%P(:,i), b, i )
        end do
        !$omp end parallel do
      end associate
    end do

  end subroutine Newstate


  subroutine Update_Conservative ( prim, primold, residual, coeff, irk, n_rk )
    use FLINT_Lib_Thermodynamic, only: co_rotot_Rtot, prim2cons, cons2prim
    use MOSE_Q1D_Lib_RK, only: RK_stage
    implicit none
    real(R8), intent(inout) :: prim(nprim)
    real(R8), intent(in)    :: primold(nprim), residual(nprim), coeff
    integer,  intent(in)    :: irk, n_rk
    real(R8) :: rho, Rgas, temperature, cons(nprim)

    cons = RK_stage( irk, n_rk, prim2cons(prim), prim2cons(primold), -residual*coeff )
    call co_rotot_Rtot( prim(1:nsc), rho, Rgas )
    temperature = prim(np) / ( rho * Rgas )
    prim = cons2prim( cons, temperature )

  end subroutine Update_Conservative


  !> Increment of (rho_s, u, p) from that of the conservative variables, through the Jacobian of the primitives
  subroutine Update_Primitive ( prim, primold, residual, coeff, irk, n_rk )
    use FLINT_Lib_Thermodynamic
    use MOSE_Q1D_Lib_RK, only: RK_stage
    implicit none
    real(R8), intent(inout) :: prim(nprim)
    real(R8), intent(in)    :: primold(nprim), residual(nprim), coeff
    integer,  intent(in)    :: irk, n_rk
    integer  :: i, T_i, Tint(2)
    real(R8) :: rho, Rgas, temperature, Tdiff, u, cp, rho_T, rho_p, h0_, Theta, Denom
    real(R8) :: res_rho, res_m, res_E, dp, dT, du, drho
    real(R8) :: res_y(nsc-1), drdy(nsc-1), dhdy(nsc-1), Y(nsc-1), dy(nsc-1), dprim(nprim)

    call co_rotot_Rtot( prim(1:nsc), rho, Rgas )
    temperature = prim(np)/(rho*Rgas)
    T_i     = int(temperature)
    Tdiff   = temperature - T_i
    Tint(1) = T_i
    Tint(2) = T_i + 1
    u     = prim(nu)
    cp    = f_cp_expr( prim(1:nsc), Tint, Tdiff, rho )
    rho_T = -rho/temperature            ! (drho/dT)_p
    rho_p = 1._R8/(Rgas*temperature)    ! (drho/dp)_T
    h0_   = H0( prim(np), prim(1:nsc), abs(u) )
    Theta = rho_p
    Denom = 1._R8/( rho*cp*Theta + rho_T )

    res_rho = -sum(residual(1:nsc))
    res_m   = -residual(nu)
    res_E   = -residual(np)

    do i = 1, nsc-1
      Y(i) = prim(i)/rho
      if ( Y(i) <= 1.e-9_R8 ) Y(i) = 0._R8
      res_y(i) = -residual(i)
      drdy(i) = -rho*( Ri_tab(i) - Ri_tab(nsc) )/Rgas
      dhdy(i) = f_tabT_expr(i,h_tab,Tint,Tdiff) - f_tabT_expr(nsc,h_tab,Tint,Tdiff)
    end do

    dp = ( res_rho*( cp*(rho + sum(Y*drdy)) - rho_T*( sum(dhdy*Y) + u**2 - h0_ ) ) &
           + sum( res_y*(rho_T*dhdy - cp*drdy) ) - rho_T*res_E + rho_T*u*res_m )*Denom
    du = ( res_m - res_rho*u )/rho
    dT = ( res_rho*( Theta*( sum(dhdy*Y) - h0_ + u**2 ) + sum(drdy*Y)/rho + 1._R8 ) &
           - sum( res_y*( Theta*dhdy + drdy/rho ) ) + Theta*( res_E - u*res_m ) )*Denom

    do i = 1, nsc-1
      dy(i) = ( res_y(i) - res_rho*Y(i) )/rho
    end do
    drho = rho_p*dp + rho_T*dT + sum(drdy*dy)
    do i = 1, nsc-1
      dprim(i) = rho*dy(i) + Y(i)*drho
    end do
    dprim(nsc) = -rho*sum(dy) + prim(nsc)/rho*drho
    dprim(nu) = du
    dprim(np) = dp

    prim = RK_stage( irk, n_rk, prim, primold, dprim*coeff )

  end subroutine Update_Primitive


  subroutine Check_And_Fix_State ( prim, b, i )
    use MOSE_Q1D_Finite_m, only: Not_Finite
    use MOSE_Q1D_Stop_m,   only: Stop_All
    implicit none
    real(R8), intent(inout) :: prim(nprim)
    integer,  intent(in)    :: b, i
    integer :: s
    character(len=300) :: msg

    if ( any( Not_Finite(prim) ) .or. prim(np) < 0._R8 ) then
      write(msg,'(A,I0,A,I0,A,*(ES12.4))') '[ERROR] integration failed in block ', b, ', cell ', i, &
        ': NaN, infinity or p < 0. rho_s u p =', prim
      call Stop_All(msg)
    end if
    do s = 1, nsc
      if ( prim(s) < 1.e-20_R8 ) prim(s) = 1.e-20_R8
    end do

  end subroutine Check_And_Fix_State

end module MOSE_Q1D_Lib_Newstate
