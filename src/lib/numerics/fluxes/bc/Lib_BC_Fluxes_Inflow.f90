!> Inlets (401-405, 408). The gas of a quasi-1D duct enters along the axis. An inlet whose condition is not met
!> (the gas of the end cell is not moving in, or the reservoir cannot push gas in) reports it, and the face is a wall.
module MOSE_Q1D_Lib_BC_Fluxes_Inflow
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use MOSE_Q1D_Global_m
  use MOSE_Q1D_Lib_BC_Fluxes
  implicit none
  private
  public :: Inlet_Stagnation, Inlet_MassFlux_T0, Inlet_MassFlux_T, Inlet_Velocity_T, Inlet_Supersonic, Stagnation_Inflow

contains

  !> 401, 402: total temperature and total pressure
  subroutine Inlet_Stagnation ( bnd, T0, p0, massf, Flux, enters )
    implicit none
    type(Bound_t), intent(in) :: bnd
    real(R8), intent(in)      :: T0, p0, massf(nsc)
    real(R8), intent(out)     :: Flux(nprim)
    logical,  intent(out)     :: enters

    call Stagnation_Inflow ( bnd, T0, p0, massf, Flux, enters )

  end subroutine Inlet_Stagnation


  !> Subsonic inflow from a reservoir, along the outgoing Riemann invariant of the end cell; sonic at most
  subroutine Stagnation_Inflow ( bnd, T0, p0, massf, Flux, enters )
    use FLINT_Lib_Thermodynamic, only: Ri_tab
    implicit none
    type(Bound_t), intent(in) :: bnd
    real(R8), intent(in)      :: T0, p0, massf(nsc)
    real(R8), intent(out)     :: Flux(nprim)
    logical,  intent(out)     :: enters
    real(R8) :: g, Rgas, a0, C, D, YA, YB, YC, Discr, u, a, p, rho
    logical  :: choked

    g    = bnd%gamma
    Rgas = sum( massf * Ri_tab(1:nsc) )
    a0   = sqrt( g * Rgas * T0 )

    C  = ( p0 / bnd%p )**( (g - 1._R8) / g ) * ( bnd%a / a0 )**2
    YC = bnd%Riem**2 - C * a0**2

    enters = ( bnd%Riem > 0._R8 .and. YC < 0._R8 ) .or. ( bnd%Riem <= 0._R8 .and. p0 > 0._R8 .and. a0 > 0._R8 )
    Flux = 0._R8
    if ( .not. enters ) return

    D  = (g - 1._R8) / 2._R8
    YA = D**2 + C * D
    YB = bnd%sgn * bnd%Riem * D
    Discr = YB**2 - YA * YC

    if ( bnd%Riem <= 0._R8 .and. - bnd%Riem * sqrt(D) > D * a0 ) then
      choked = .true.
    else
      u = ( YB - bnd%sgn * sqrt(Discr) ) / YA
      a = sqrt( max( 0._R8, a0**2 - D * u**2 ) )
      choked = ( bnd%sgn * u + a <= 0._R8 )
    end if
    if ( choked ) then
      a = a0 / sqrt( 1._R8 + D )
      u = - bnd%sgn * a
    end if

    p   = p0 * ( a / a0 )**( 2._R8 * g / (g - 1._R8) )
    rho = g * p / a**2
    call Flux_From_State ( massf * rho, u, p, bnd%area, Flux )

  end subroutine Stagnation_Inflow


  !> 403: mass flux and total temperature, the pressure from the end cell
  subroutine Inlet_MassFlux_T0 ( bnd, T0, mflux, massf, Flux, enters )
    use FLINT_Lib_Thermodynamic, only: f_tabT, cp_tab, Ri_tab
    implicit none
    type(Bound_t), intent(in) :: bnd
    real(R8), intent(in)      :: T0, mflux, massf(nsc)
    real(R8), intent(out)     :: Flux(nprim)
    logical,  intent(out)     :: enters
    real(R8) :: cp, Rgas, g, p, T, rho
    integer  :: s

    Flux = 0._R8
    enters = bnd%sgn * bnd%u < 0._R8
    if ( .not. enters ) return

    cp = 0._R8
    do s = 1, nsc
      cp = cp + massf(s) * f_tabT( T0, s, cp_tab )
    end do
    Rgas = sum( massf * Ri_tab(1:nsc) )

    g   = - bnd%sgn * abs(mflux)
    p   = bnd%p
    T   = ( -cp + sqrt( cp**2 + 2._R8*cp*T0*(g*Rgas/p)**2 ) ) * ( p / (g*Rgas) )**2
    rho = p / (Rgas * T)
    call Flux_From_State ( massf * rho, g / rho, p, bnd%area, Flux )

  end subroutine Inlet_MassFlux_T0


  !> 404: mass flux and static temperature, the pressure from the end cell; rel weighs the imposed mass flux
  subroutine Inlet_MassFlux_T ( bnd, T, mflux, rel, massf, Flux, enters )
    use FLINT_Lib_Thermodynamic, only: Ri_tab
    implicit none
    type(Bound_t), intent(in) :: bnd
    real(R8), intent(in)      :: T, mflux, rel, massf(nsc)
    real(R8), intent(out)     :: Flux(nprim)
    logical,  intent(out)     :: enters
    real(R8) :: rho, g

    Flux = 0._R8
    enters = bnd%sgn * bnd%u < 0._R8
    if ( .not. enters ) return

    rho = bnd%p / ( sum( massf * Ri_tab(1:nsc) ) * T )
    g   = - bnd%sgn * abs(mflux)
    g   = rel * g + (1._R8 - rel) * bnd%u * rho
    call Flux_From_State ( massf * rho, g / rho, bnd%p, bnd%area, Flux )

  end subroutine Inlet_MassFlux_T


  !> 408: velocity and static temperature, the pressure from the end cell; rel weighs the imposed velocity
  subroutine Inlet_Velocity_T ( bnd, T, un, rel, massf, Flux, enters )
    use FLINT_Lib_Thermodynamic, only: Ri_tab
    implicit none
    type(Bound_t), intent(in) :: bnd
    real(R8), intent(in)      :: T, un, rel, massf(nsc)
    real(R8), intent(out)     :: Flux(nprim)
    logical,  intent(out)     :: enters
    real(R8) :: rho, u

    Flux = 0._R8
    enters = bnd%sgn * bnd%u < 0._R8
    if ( .not. enters ) return

    rho = bnd%p / ( sum( massf * Ri_tab(1:nsc) ) * T )
    u   = rel * (- bnd%sgn * abs(un)) + (1._R8 - rel) * bnd%u
    call Flux_From_State ( massf * rho, u, bnd%p, bnd%area, Flux )

  end subroutine Inlet_Velocity_T


  !> 405: supersonic inflow of given Mach number, static temperature and static pressure; rel weighs the imposed Mach
  !> number and pressure
  subroutine Inlet_Supersonic ( bnd, Mach, T, p, rel, massf, Flux, enters )
    use FLINT_Lib_Thermodynamic, only: Ri_tab, f_ss
    implicit none
    type(Bound_t), intent(in) :: bnd
    real(R8), intent(in)      :: Mach, T, p, rel, massf(nsc)
    real(R8), intent(out)     :: Flux(nprim)
    logical,  intent(out)     :: enters
    real(R8) :: outer(nprim), Rgas, rho, Mach_loc, p_loc

    Flux = 0._R8
    enters = bnd%sgn * bnd%u < 0._R8
    if ( .not. enters ) return

    Mach_loc = rel * Mach + (1._R8 - rel) * abs(bnd%u) / bnd%a
    p_loc    = rel * p + (1._R8 - rel) * bnd%p
    Rgas     = sum( massf * Ri_tab(1:nsc) )
    rho      = p_loc / (Rgas * T)
    outer(1:nsc) = rho * massf
    outer(np)    = p_loc
    outer(nu)    = - bnd%sgn * Mach_loc * f_ss ( outer(1:nsc), p_loc, rho, Rgas )

    call Flux_Prescribed_State ( bnd, outer, Flux )

  end subroutine Inlet_Supersonic

end module MOSE_Q1D_Lib_BC_Fluxes_Inflow
