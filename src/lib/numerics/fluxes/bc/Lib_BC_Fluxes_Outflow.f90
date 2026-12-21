!> Outlet (406), ambient (407) and extrapolation (400)
module MOSE_Q1D_Lib_BC_Fluxes_Outflow
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use MOSE_Q1D_Global_m
  use MOSE_Q1D_Lib_BC_Fluxes
  implicit none
  private
  public :: Outlet, Far_Field, Extrapolation

contains

  !> 400: the flux of the state of the end cell
  subroutine Extrapolation ( bnd, Flux )
    implicit none
    type(Bound_t), intent(in) :: bnd
    real(R8), intent(out)     :: Flux(nprim)

    call Flux_From_State ( bnd%prim(1:nsc), bnd%u, bnd%p, bnd%area, Flux )

  end subroutine Extrapolation


  !> 406: back pressure for a subsonic outflow; leaves reports whether the gas of the end cell moves out
  subroutine Outlet ( bnd, p_back, rel, Flux, leaves )
    implicit none
    type(Bound_t), intent(in) :: bnd
    real(R8), intent(in)      :: p_back, rel
    real(R8), intent(out)     :: Flux(nprim)
    logical,  intent(out)     :: leaves

    Flux = 0._R8
    leaves = bnd%sgn * bnd%u >= 0._R8
    if ( .not. leaves ) return

    call Outflow_State ( bnd, rel * p_back + (1._R8 - rel) * bnd%p, Flux )

  end subroutine Outlet


  !> Isentropic expansion or compression of the end cell to the pressure p_back, along its outgoing Riemann invariant.
  !> A supersonic cell keeps its state.
  subroutine Outflow_State ( bnd, p_back, Flux )
    implicit none
    type(Bound_t), intent(in) :: bnd
    real(R8), intent(in)      :: p_back
    real(R8), intent(out)     :: Flux(nprim)
    real(R8) :: g, Mach, delta, pstar, p, a, u, rho

    g    = bnd%gamma
    Mach = abs(bnd%u) / bnd%a

    if ( Mach < 1._R8 .and. p_back > 0._R8 ) then
      delta = 0.5_R8 * (g - 1._R8)
      pstar = bnd%p * ( (1._R8 + delta*Mach**2) / (1._R8 + delta) )**( g / (g - 1._R8) )
      p   = max( p_back, pstar )
      a   = bnd%a * ( p / bnd%p )**( (g - 1._R8) / (2._R8*g) )
      u   = ( bnd%Riem - a ) / ( bnd%sgn * delta )
      rho = g * p / a**2
      call Flux_From_State ( bnd%prim(1:nsc) / bnd%rho * rho, u, p, bnd%area, Flux )
    else
      call Flux_From_State ( bnd%prim(1:nsc), bnd%u, bnd%p, bnd%area, Flux )
    end if

  end subroutine Outflow_State


  !> 407: an ambient of total state (T0, p0) and static pressure p_back: gas enters from the reservoir where it can,
  !> else the face is an outlet to p_back
  subroutine Far_Field ( bnd, T0, p0, p_back, massf, Flux )
    use MOSE_Q1D_Lib_BC_Fluxes_Inflow, only: Stagnation_Inflow
    implicit none
    type(Bound_t), intent(in) :: bnd
    real(R8), intent(in)      :: T0, p0, p_back, massf(nsc)
    real(R8), intent(out)     :: Flux(nprim)
    logical :: enters

    call Stagnation_Inflow ( bnd, T0, p0, massf, Flux, enters )
    if ( enters ) return

    if ( bnd%sgn * bnd%u >= 0._R8 ) then
      call Outflow_State ( bnd, p_back, Flux )
    else
      call Outlet_Moving_In ( bnd, p_back, Flux )
    end if

  end subroutine Far_Field


  !> The gas of the end cell moves in, but the reservoir cannot feed it: expansion towards p_back, at rest at least
  subroutine Outlet_Moving_In ( bnd, p_back, Flux )
    implicit none
    type(Bound_t), intent(in) :: bnd
    real(R8), intent(in)      :: p_back
    real(R8), intent(out)     :: Flux(nprim)
    real(R8) :: g, p_stop, p, a, u, rho

    Flux = 0._R8
    if ( bnd%Riem <= 0._R8 .or. p_back <= 0._R8 ) return

    g = bnd%gamma
    p_stop = bnd%p * ( bnd%Riem / bnd%a )**( 2._R8 * g / (g - 1._R8) )
    if ( p_back < p_stop ) then
      p = p_back
      a = bnd%a * ( p_back / bnd%p )**( (g - 1._R8) / (2._R8*g) )
    else
      p = p_stop
      a = bnd%Riem
    end if
    u   = bnd%sgn * ( bnd%Riem - a ) / ( 0.5_R8 * (g - 1._R8) )
    rho = g * p / a**2
    call Flux_From_State ( bnd%prim(1:nsc) / bnd%rho * rho, u, p, bnd%area, Flux )

  end subroutine Outlet_Moving_In

end module MOSE_Q1D_Lib_BC_Fluxes_Outflow
