!> Nozzle inlet (420): a reservoir of total state (T0, p0) whose behaviour follows the pressure p of the end cell:
!>   p_sub <= p < p0     : subsonic inflow with the total state (T0, p0)
!>   p_shock <= p < p_sub: subsonic inflow with the total temperature T0 and the mass flux g
!>   p < p_shock         : supersonic inflow, the design exit state of the nozzle of mass flux g
!> A cell at p >= p0, or whose gas is not moving in, closes the face.
module MOSE_Q1D_Lib_BC_Fluxes_Inflow_Nozzle
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use MOSE_Q1D_Global_m
  use MOSE_Q1D_Lib_BC_Fluxes
  implicit none
  private
  public :: Inlet_Nozzle, Nozzle_Design_State

  integer, parameter :: MODE_TOTAL_PRESSURE = 0, MODE_MASS_FLUX = 1

contains

  subroutine Inlet_Nozzle ( bnd, T0, p0, p_sub, p_shock, mflux, p_design, rho_design, massf, Flux, enters )
    implicit none
    type(Bound_t), intent(in) :: bnd
    real(R8), intent(in)      :: T0, p0, p_sub, p_shock, mflux, p_design, rho_design, massf(nsc)
    real(R8), intent(out)     :: Flux(nprim)
    logical,  intent(out)     :: enters
    real(R8) :: outer(nprim), g

    Flux = 0._R8
    enters = bnd%sgn * bnd%u < 0._R8 .and. bnd%p < p0
    if ( .not. enters ) return

    g = - bnd%sgn * abs(mflux)

    if ( bnd%p >= p_sub ) then
      call Nozzle_Subsonic ( bnd, MODE_TOTAL_PRESSURE, T0, p0, massf, Flux )
    else if ( bnd%p >= p_shock ) then
      call Nozzle_Subsonic ( bnd, MODE_MASS_FLUX, T0, g, massf, Flux )
    else
      outer(1:nsc) = rho_design * massf
      outer(nu)    = g / rho_design
      outer(np)    = p_design
      call Flux_Prescribed_State ( bnd, outer, Flux )
    end if

  end subroutine Inlet_Nozzle


  !> Subsonic inflow: Newton iterations on the temperature of the face, along the isentrope of the end cell and its
  !> outgoing Riemann invariant, until the total pressure (target = p0) or the total enthalpy at the mass flux
  !> (target = g) of the reservoir is matched
  subroutine Nozzle_Subsonic ( bnd, mode, T0, target, massf, Flux )
    use FLINT_Lib_Thermodynamic, only: f_tabT, h_tab, cp_tab, dcpi_tab, Ri_tab
    implicit none
    type(Bound_t), intent(in) :: bnd
    integer,  intent(in)      :: mode
    real(R8), intent(in)      :: T0, target, massf(nsc)
    real(R8), intent(out)     :: Flux(nprim)
    integer, parameter :: max_iter = 100
    integer  :: it
    real(R8) :: Rgas, Rgas_c, massf_c(nsc), T_c, T, cp, dcp, g, a, p, u, da, du, dp, dgam, h0, h3, T3, p03, dp0
    real(R8) :: fun, rho3, dT, h0_iter, err

    Rgas = sum( massf * Ri_tab(1:nsc) )        ! reservoir gas
    Rgas_c = bnd%Rgas                          ! gas of the end cell
    massf_c = bnd%prim(1:nsc) / bnd%rho
    h0 = Mix ( T0, massf, h_tab )
    T_c = bnd%p / bnd%rho / Rgas_c
    T = 1.1_R8 * T_c
    err = 1._R8
    it = 0

    do while ( err >= 1.e-6_R8 .and. it < max_iter )
      it = it + 1
      call Face_State ( T )
      dp   = bnd%p * exp(fun) * cp / (Rgas_c * T)
      dgam = - Rgas_c * dcp / ( cp - Rgas_c )**2
      da   = sqrt(Rgas_c) * 0.5_R8 / sqrt( g*T ) * ( g + T*dgam )
      du   = ( -da*bnd%sgn*(g - 1._R8)*0.5_R8 - (bnd%Riem - a)*(bnd%sgn*dgam*0.5_R8) ) &
             / ( bnd%sgn*(g - 1._R8)*0.5_R8 )**2

      if ( mode == MODE_TOTAL_PRESSURE ) then
        T3 = Temperature_Of_Enthalpy ( h0 - 0.5_R8*u**2, massf, 0.9_R8*T0 )
        call Trapezoidal ( T3, T0, massf, Rgas, fun )
        p03 = p * exp(fun)
        err = abs(p03 - target) / target
        dp0 = dp * exp(fun) + p * exp(fun) / (Rgas*T3) * u * du
        T = T - (p03 - target) / dp0
      else
        dT = (1._R8/Rgas/target) * (dp * u + du * p)
        rho3 = target / u
        T3 = p / (Rgas * rho3)
        h3 = Mix ( T3, massf, h_tab )
        h0_iter = h3 + 0.5_R8*u**2
        err = abs(h0 - h0_iter) / abs(h0)
        T = T - (h0_iter - h0) / ( Mix ( T3, massf, cp_tab ) * dT + u * du )
      end if
    end do

    call Face_State ( T )
    if ( mode == MODE_TOTAL_PRESSURE ) then
      T3 = Temperature_Of_Enthalpy ( h0 - 0.5_R8*u**2, massf, 0.9_R8*T0 )
      rho3 = p / (Rgas * T3)
    else
      rho3 = target / u
    end if

    call Flux_From_State ( massf * rho3, u, p, bnd%area, Flux )

  contains

    !> Sound speed, pressure and velocity of the face at the temperature Tf of the isentrope of the end cell
    subroutine Face_State ( Tf )
      real(R8), intent(in) :: Tf

      cp  = Mix ( Tf, massf_c, cp_tab )
      dcp = Mix ( Tf, massf_c, dcpi_tab )
      g   = cp / (cp - Rgas_c)
      a   = sqrt( g * Rgas_c * Tf )
      call Trapezoidal ( T_c, Tf, massf_c, Rgas_c, fun )
      p   = bnd%p * exp(fun)
      u   = (bnd%Riem - a) / ( bnd%sgn * (g - 1._R8) * 0.5_R8 )

    end subroutine Face_State

  end subroutine Nozzle_Subsonic


  !> Mass-fraction average of a tabulated property
  pure real(R8) function Mix ( T, massf, tab ) result(v)
    use FLINT_Lib_Thermodynamic, only: f_tabT
    implicit none
    real(R8), intent(in) :: T, massf(:)
    real(R8), intent(in), allocatable :: tab(:,:)
    integer :: s

    v = 0._R8
    do s = 1, nsc
      v = v + massf(s) * f_tabT( T, s, tab )
    end do

  end function Mix


  pure real(R8) function Temperature_Of_Enthalpy ( h, massf, T_start ) result(T)
    use FLINT_Lib_Thermodynamic, only: h_tab, cp_tab
    implicit none
    real(R8), intent(in) :: h, massf(:), T_start
    real(R8) :: h_T, err
    integer  :: it

    T = T_start
    err = 1._R8
    it = 0
    do while ( err >= 1.e-6_R8 .and. it < 100 )
      it = it + 1
      h_T = Mix ( T, massf, h_tab )
      err = abs(h - h_T) / abs(h)
      T = T - (h_T - h) / Mix ( T, massf, cp_tab )
    end do

  end function Temperature_Of_Enthalpy


  !> The states of a choked-nozzle record (420) that depend on the record alone, computed once at set-up (IO_BC): the
  !> choked mass flux Gstar of the reservoir (T0, p0, mass fractions BC_ci) at its critical temperature Tstar, the
  !> supersonic design exit state of the mass flux g > 0, pressure p_design and density rho_design, and the pressure
  !> p_shock behind a normal shock standing at that exit, on the tables of the gas with the arithmetic of the face
  !> (f_tabT; the isentrope p(T) = p0/exp(int_T^T0 cp/(R T') dT') by Trapezoidal; rho = p/(R T)). Along the isentrope
  !> the mass flux G(T) = rho(T) sqrt(2 (h0 - h(T))) is zero at T0 and grows as T falls, up to its maximum at the
  !> sonic throat.
  !>   Gstar: the maximum of G on [Tlo, T0], Tlo = max(Tmin, 1) the coldest state of the tables, by a scan of 65
  !>   points and a golden-section search down to 1e-10 T0 (at most 41 steps), the algorithm and the arithmetic with
  !>   which the boundary-condition builder of ATLAS computes the g it writes for an exit at the throat.
  !>   Design state: the root on [Tlo, Tstar] of phi(T) = h(T) + (g/rho(T))**2/2 - h0, which is <= 0 exactly where
  !>   G(T) >= g, so phi(Tlo) > 0 > phi(Tstar) brackets it. Newton steps from 0.5 T0 with the operations and the stop
  !>   test of the face (|phi| < 1e-9 |h0|), taken only inside the bracket; a bisection otherwise and after 32 Newton
  !>   steps in a row. The bracket halves at least every 33 steps, and from T0 < 2**14 K down to 4 units in the last
  !>   place of T > 1 K it takes at most 66 halvings: 2178 steps at most. With g up to 1e-9 above Gstar the state is
  !>   the sonic one, at Tstar; with g at Gstar to the rounding it is Tstar, or the root that the stop test of the face
  !>   allows, within 1e-5 Tstar in air, when phi(Tstar) rounds below zero.
  !>   p_shock: a normal shock keeps the mass flux g, the total enthalpy h0 and the impulse I = p + g u. The states of
  !>   g and h0 lie on the line u(T) = sqrt(2 (h0 - h(T))), p(T) = g R T/u(T), whose impulse I(T) = p(T) + g u(T)
  !>   falls with T on its supersonic side and grows on its subsonic side, from its minimum at the sonic state; the
  !>   state behind the shock is the state of the subsonic side with the impulse I_e = p_design + g u_e of the design
  !>   state (u_e = g/rho_design). Its T is the root on [Tstar, T0] of f(T) = g R T + g u(T)**2 - I_e u(T), that is
  !>   u(T) (I(T) - I_e), which is g R T0 > 0 at T0 (u = 0) and below zero at Tstar for a supersonic design state,
  !>   whose impulse is above the minimum: a bisection from there down to 4 units in the last place of T (at most 64
  !>   halvings from T0 < 2**14 K, 69 from T0 < 2**19 K; bound 70), and p_shock = g R T/u(T) at the end of the
  !>   bracket where f < 0, where u > 0. With f(Tstar) >= 0 no shock stands: p_shock = p_design. A design state at
  !>   the sonic one (an exit at the throat) has u_e >= u(Tstar), the sonic speed, so that
  !>   f(Tstar) = rho_design (u_e - u(Tstar)) (R Tstar - u_e u(Tstar)) <= 0 up to the rounding: the bisection ends
  !>   next to Tstar, with p_shock >= p_design, since p(T) grows with T and p(Tstar) = g R Tstar/u(Tstar) >= p_design.
  !> status: 0 the design state; 1 the sonic state; 2 T0 not above Tlo, or the maximum of G at an end of [Tlo, T0] (the
  !> tables do not hold the sonic state); 3 g above (1 + 1e-9) Gstar; 4 phi(Tlo) <= 0 (the design state lies below the
  !> tables); 5 a loop did not end within its bound (not reached with a valid bracket); 6 T0 above Tmax - 1, where the
  !> interpolation of the tables ends (f_tabT holds their values above it).
  subroutine Nozzle_Design_State ( BC_T0, BC_p0, g, BC_ci, Gstar, p_design, rho_design, p_shock, status )
    use FLINT_Lib_Thermodynamic
    implicit none
    real(R8), intent(in)  :: BC_T0, BC_p0, g, BC_ci(nsc)
    real(R8), intent(out) :: Gstar, p_design, rho_design, p_shock
    integer, intent(out)  :: status
    ! Local
    integer,  parameter :: nscan = 64, max_golden = 60, max_newton = 32, max_steps = 2300, max_shock = 70
    real(R8), parameter :: gr = 0.6180339887498949_R8           ! golden ratio conjugate
    real(R8), parameter :: band = 1.0e-9_R8                     ! g accepted up to (1 + band) Gstar
    integer  :: s, k, kmax, it, run
    real(R8) :: h0_, Rgas, Tlo, Ta, Tb, Tc, Td, Gc, Gd, Gmax, Tstar, fun_T
    real(R8) :: a, b, x, c, phi, dphi, diff, T_e
    real(R8) :: I_e, f_s, u_s, T_s

    status = 5
    Gstar = 0d0
    p_design = 0d0
    rho_design = 0d0
    p_shock = 0d0
    h0_ = 0d0
    Rgas = 0d0
    do s = 1, nsc
      h0_ = h0_ + BC_ci(s) * f_tabT( BC_T0,s,h_tab )
      Rgas = Rgas + BC_ci(s) * Ri_tab(s)
    enddo
    Tlo = real(max(Tmin, 1), R8)
    if (.not. (BC_T0 > Tlo)) then         ! the isentrope from T0 has no state in the tables
      status = 2
      return
    endif
    if (BC_T0 > real(Tmax - 1, R8)) then  ! above Tmax - 1 f_tabT holds the values of the tables: T0 outside them
      status = 6
      return
    endif

    ! Throat: a scan of [Tlo, T0] for the bracket of the maximum of G ...
    kmax = 0
    Gmax = -1d0
    do k = 0, nscan
      Tc = Tlo + (BC_T0 - Tlo) * real(k, R8) / real(nscan, R8)
      Gc = Mass_Flux ( Tc )
      if (Gc > Gmax) then
        Gmax = Gc
        kmax = k
      endif
    enddo
    if (kmax == 0 .or. kmax == nscan) then
      status = 2
      return
    endif
    ! ... then a golden-section search inside it
    Ta = Tlo + (BC_T0 - Tlo) * real(kmax - 1, R8) / real(nscan, R8)
    Tb = Tlo + (BC_T0 - Tlo) * real(kmax + 1, R8) / real(nscan, R8)
    Tc = Tb - gr * (Tb - Ta)
    Td = Ta + gr * (Tb - Ta)
    Gc = Mass_Flux ( Tc )
    Gd = Mass_Flux ( Td )
    do it = 1, max_golden
      if (.not. (Tb - Ta > 1.0e-10_R8 * BC_T0)) exit
      if (Gc > Gd) then
        Tb = Td; Td = Tc; Gd = Gc
        Tc = Tb - gr * (Tb - Ta)
        Gc = Mass_Flux ( Tc )
      else
        Ta = Tc; Tc = Td; Gc = Gd
        Td = Ta + gr * (Tb - Ta)
        Gd = Mass_Flux ( Td )
      endif
    enddo
    if (Tb - Ta > 1.0e-10_R8 * BC_T0) return
    Tstar = 0.5d0 * (Ta + Tb)
    Gstar = Mass_Flux ( Tstar )

    if (g > (1d0 + band) * Gstar) then
      status = 3
      return
    endif

    call Design_Residual ( Tstar, phi, dphi, diff )
    if (phi >= 0d0) then
      T_e = Tstar
      status = 1
    else
      call Design_Residual ( Tlo, phi, dphi, diff )
      if (phi <= 0d0) then
        status = 4
        return
      endif
      a = Tlo
      b = Tstar
      x = 0.5d0 * BC_T0
      if (.not. (x > a .and. x < b)) x = 0.5d0 * (a + b)
      run = 0
      do it = 1, max_steps
        call Design_Residual ( x, phi, dphi, diff )
        if (phi > 0d0) then
          a = x
        else if (phi < 0d0) then
          b = x
        else
          T_e = x
          status = 0
          exit
        endif
        c = x - phi/dphi
        ! The stop test of the face, which takes the step c as well
        if (diff < 1.d-9) then
          if (c >= a .and. c <= b) then
            T_e = c
          else
            T_e = x
          endif
          status = 0
          exit
        endif
        if (b - a <= 4d0 * spacing(b)) then
          T_e = x
          status = 0
          exit
        endif
        if (c > a .and. c < b .and. run < max_newton) then
          x = c
          run = run + 1
        else
          x = 0.5d0 * (a + b)
          run = 0
        endif
      enddo
      if (status == 5) return
    endif

    call Trapezoidal ( T_e, BC_T0, BC_ci, Rgas, fun_T )
    p_design = BC_P0 / exp (fun_T)
    rho_design = p_design / ( Rgas * T_e )

    ! The pressure behind a normal shock standing at the design exit: the state of mass flux g, total enthalpy h0 and
    ! impulse I_e on the subsonic side of their line, by bisection of f on [Tstar, T0]
    I_e = p_design + g * ( g / rho_design )
    call Shock_Residual ( Tstar, f_s, u_s )
    if (f_s >= 0d0) then
      p_shock = p_design
    else
      a = Tstar
      b = BC_T0
      T_s = 0d0
      do it = 1, max_shock
        if (b - a <= 4d0 * spacing(b)) then
          T_s = a
          exit
        endif
        x = 0.5d0 * (a + b)
        call Shock_Residual ( x, f_s, u_s )
        if (f_s < 0d0) then
          a = x
        else if (f_s > 0d0) then
          b = x
        else
          T_s = x
          exit
        endif
      enddo
      if (.not. (T_s > 0d0)) then
        status = 5
        return
      endif
      call Shock_Residual ( T_s, f_s, u_s )
      p_shock = g * Rgas * T_s / u_s
    endif

  contains

    !> The mass flux G(T) of the isentropic expansion from (T0, p0)
    function Mass_Flux ( T ) result ( G )
      real(R8), intent(in) :: T
      real(R8) :: G
      integer  :: s
      real(R8) :: h, p, rho, fun_T

      h = 0d0
      do s = 1, nsc
        h = h + BC_ci(s) * f_tabT( T,s,h_tab )
      enddo
      call Trapezoidal ( T, BC_T0, BC_ci, Rgas, fun_T )
      p = BC_p0 / exp (fun_T)
      rho = p / ( Rgas * T )
      G = rho * sqrt ( max ( 2d0 * (h0_ - h), 0d0 ) )

    end function Mass_Flux

    !> phi(T) = h(T) + (g/rho(T))**2/2 - h0, its derivative and |phi|/|h0|, with the operations of the face
    subroutine Design_Residual ( Sup_T, phi, dh0_Sup, diff_h0_ )
      real(R8), intent(in)  :: Sup_T
      real(R8), intent(out) :: phi, dh0_Sup, diff_h0_
      integer  :: s
      real(R8) :: hSup, cpSup, fun_T, Sup_p, Sup_rho, uSup, Sup_h0_, dpSup, duSup

      hSup = 0d0
      cpSup = 0d0
      do s = 1, nsc
        hSup = hSup + BC_ci(s) * f_tabT( Sup_T,s,h_tab )
        cpSup = cpSup + BC_ci(s) * f_tabT( Sup_T,s,cp_tab )
      enddo
      call Trapezoidal ( Sup_T, BC_T0, BC_ci, Rgas, fun_T )
      Sup_p = BC_P0 / exp (fun_T)
      Sup_rho = Sup_p / ( Rgas * Sup_T )
      uSup = g / Sup_rho
      Sup_h0_ = hSup + 0.5d0 * uSup ** 2
      diff_h0_ = abs(Sup_h0_-h0_)/abs(h0_)
      dpSup = BC_P0 / exp (fun_T) * cpSup / (Rgas * Sup_T)
      duSup = g * Rgas * (Sup_p - dpSup * Sup_T) / Sup_p**2
      dh0_Sup = cpSup + uSup * duSup
      phi = Sup_h0_ - h0_

    end subroutine Design_Residual

    !> f(T) = g R T + g u(T)**2 - I_e u(T) = u(T) (I(T) - I_e) and u(T) = sqrt(2 (h0 - h(T))) on the line of the
    !> mass flux g and the total enthalpy h0, whose state at T has the impulse I(T) = g R T/u(T) + g u(T)
    subroutine Shock_Residual ( T, f, u )
      real(R8), intent(in)  :: T
      real(R8), intent(out) :: f, u
      integer  :: s
      real(R8) :: h

      h = 0d0
      do s = 1, nsc
        h = h + BC_ci(s) * f_tabT( T,s,h_tab )
      enddo
      u = sqrt ( max ( 2d0 * (h0_ - h), 0d0 ) )
      f = g * Rgas * T + g * u**2 - I_e * u

    end subroutine Shock_Residual

  end subroutine Nozzle_Design_State


  subroutine Trapezoidal ( sup_T, BC_T0, BC_ci, Rgas, integral )
    use FLINT_Lib_Thermodynamic
    implicit none
    integer :: i, s
    real(R8), intent(in) :: sup_T, BC_T0, Rgas, BC_ci(nsc)
    real(R8), intent(out) :: integral
    real(R8), allocatable :: T_vec (:)
    integer :: int_sx, int_dx, n_points
    real(R8) :: cp_inf, cp_sup

    ! Compute all cps for the integration temperature interval
    if (sup_T > BC_T0) then
      int_sx = ceiling(BC_T0)
      int_dx = floor(Sup_T)
    else
      int_sx = ceiling( Sup_T )
      int_dx = floor( BC_T0 )
    endif

    n_points = int_dx-int_sx + 3
    integral = 0d0
    allocate(T_vec(n_points))

    if (sup_T > BC_T0) then
      T_vec(1) = BC_T0
      T_vec(n_points) = Sup_T
    else
      T_vec(1) = Sup_T
      T_vec(n_points) = BC_T0
    endif

    do i = 2,n_points-1
      T_vec(i) = int_sx + (i-2)
    enddo

    do i = 1,n_points-1
      cp_inf = 0d0
      cp_sup = 0d0
      do s = 1,nsc
        cp_inf = cp_inf + BC_ci(s) * f_tabT(T_vec(i),s,cp_tab )
        cp_sup = cp_sup + BC_ci(s) * f_tabT(T_vec(i+1),s,cp_tab )
      enddo
      integral = integral + 0.5d0 * (T_vec(i+1) - T_vec(i)) * (cp_inf/Rgas/T_vec(i) + cp_sup/Rgas/T_vec(i+1))
    enddo

    if (sup_T > BC_T0) integral = - integral 
  
  end subroutine Trapezoidal

end module MOSE_Q1D_Lib_BC_Fluxes_Inflow_Nozzle
