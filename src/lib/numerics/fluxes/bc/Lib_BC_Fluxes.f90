!> Common tools of the boundary fluxes. A boundary is one of the two ends of a block: face 1 (i = 0) or face 2
!> (i = ni). Every flux is taken along growing i, over the area of the face, as the fluxes of the interior faces; the
!> outward direction of the end is -1 (face 1) or +1 (face 2).
module MOSE_Q1D_Lib_BC_Fluxes
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use MOSE_Q1D_Advanced_Types_m
  use MOSE_Q1D_Global_m
  implicit none
  private
  public :: Bound_t, Get_Bound, Flux_From_State, Flux_From_Riemann, Flux_Prescribed_State, Flux_Wall

  !> State of the end cell of a block and of the face it touches
  type :: Bound_t
    integer  :: f = 1            !< Face (1, 2)
    real(R8) :: sgn = -1._R8     !< Outward direction: -1 (face 1), +1 (face 2)
    real(R8) :: area = 0._R8
    real(R8), allocatable :: prim(:)      !< Primitives of the end cell
    real(R8), allocatable :: inner(:)     !< Primitives of the next cell
    real(R8) :: dl = 0._R8, dl_inner = 0._R8
    real(R8) :: u = 0._R8, p = 0._R8, rho = 0._R8, Rgas = 0._R8, a = 0._R8, gamma = 0._R8
    real(R8) :: Riem = 0._R8     !< a + sgn (gamma-1)/2 u, the Riemann invariant that leaves the domain
  end type Bound_t

contains

  subroutine Get_Bound(blk, f, bnd)
    use FLINT_Lib_Thermodynamic, only: co_rotot_Rtot, f_ss, f_gamma
    implicit none
    type(MOSE_Q1D_block_type), intent(in) :: blk
    integer, intent(in) :: f
    type(Bound_t), intent(out) :: bnd
    integer :: ic, inext

    ic = merge(1, blk%ni, f == 1)
    inext = ic
    if (blk%ni > 1) inext = ic + merge(1, -1, f == 1)

    bnd%f     = f
    bnd%sgn   = merge(-1._R8, 1._R8, f == 1)
    bnd%area  = blk%A(merge(0, blk%ni, f == 1))
    bnd%prim  = blk%P(:,ic)
    bnd%inner = blk%P(:,inext)
    bnd%dl       = blk%dl(ic)
    bnd%dl_inner = blk%dl(inext)
    bnd%u = bnd%prim(nu)
    bnd%p = bnd%prim(np)
    call co_rotot_Rtot ( bnd%prim(1:nsc), bnd%rho, bnd%Rgas )
    bnd%a     = f_ss    ( bnd%prim(1:nsc), bnd%p, bnd%rho, bnd%Rgas )
    bnd%gamma = f_gamma ( bnd%prim(1:nsc), bnd%p, bnd%rho, bnd%Rgas )
    bnd%Riem  = bnd%a + bnd%sgn * 0.5_R8 * (bnd%gamma - 1._R8) * bnd%u

  end subroutine Get_Bound


  !> Inviscid flux of the state (partial densities, velocity, pressure) of a face
  pure subroutine Flux_From_State ( rho_s, u, p, area, Flux )
    use FLINT_Lib_Thermodynamic, only: f_tabT, h_tab, Ri_tab
    implicit none
    real(R8), intent(in)  :: rho_s(:), u, p, area
    real(R8), intent(out) :: Flux(:)
    real(R8) :: rho, Rgas, T, h, mdot
    integer  :: s

    rho  = sum( rho_s(1:nsc) )
    Rgas = sum( rho_s(1:nsc) * Ri_tab(1:nsc) ) / rho
    T    = p / (Rgas * rho)
    h    = 0._R8
    do s = 1, nsc
      h = h + rho_s(s) / rho * f_tabT( T, s, h_tab )
      Flux(s) = rho_s(s) * u * area
    end do
    mdot = rho * u * area
    Flux(nu) = mdot * u + p * area
    Flux(np) = mdot * ( 0.5_R8 * u**2 + h )

  end subroutine Flux_From_State


  !> Flux of the Riemann problem between the primitive states L and R (L on the side of the smaller i)
  subroutine Flux_From_Riemann ( L, R, area, Flux, sensor )
    use FLINT_Lib_Thermodynamic, only: co_rotot_Rtot, f_ss
    use MOSE_Q1D_Mod_Riemann, only: Riemann
    implicit none
    real(R8), intent(in)  :: L(nprim), R(nprim), area
    real(R8), intent(out) :: Flux(nprim)
    real(R8), intent(in), optional :: sensor     !< Shock detector of the face; 1 when absent
    real(R8) :: rhoL, rhoR, RgasL, RgasR, aL, aR, F_r, F_u, F_v, F_w, F_E, beta

    beta = 1._R8
    if (present(sensor)) beta = sensor

    call co_rotot_Rtot ( L(1:nsc), rhoL, RgasL )
    call co_rotot_Rtot ( R(1:nsc), rhoR, RgasR )
    aL = f_ss ( L(1:nsc), L(np), rhoL, RgasL )
    aR = f_ss ( R(1:nsc), R(np), rhoR, RgasR )

    call Riemann ( L(1:nsc), L(nu), 0._R8, 0._R8, L(np), aL, rhoL, &
                   R(1:nsc), R(nu), 0._R8, 0._R8, R(np), aR, rhoR, &
                   beta, aL, aR, 1._R8, 0._R8, 0._R8, F_r, F_u, F_v, F_w, F_E )

    if (F_r >= 0._R8) then
      Flux(1:nsc) = F_r * area * L(1:nsc) / rhoL
    else
      Flux(1:nsc) = F_r * area * R(1:nsc) / rhoR
    end if
    Flux(nu) = F_u * area
    Flux(np) = F_E * area

  end subroutine Flux_From_Riemann


  !> Flux between a prescribed state outside the face and the end cell, reconstructed at the face with the limiter
  subroutine Flux_Prescribed_State ( bnd, outer, Flux )
    use MOSE_Q1D_Lib_Limiters, only: rlimiter
    implicit none
    type(Bound_t), intent(in) :: bnd
    real(R8), intent(in)      :: outer(nprim)
    real(R8), intent(out)     :: Flux(nprim)
    real(R8) :: face(nprim)
    integer  :: s

    ! Limited difference across the end cell, between the next cell and the outer state (arguments in the order of
    ! growing i)
    do s = 1, nprim
      if (bnd%f == 1) then
        face(s) = bnd%prim(s) - 0.5_R8 * rlimiter ( bnd%inner(s) - bnd%prim(s), bnd%prim(s) - outer(s), 2._R8, 2._R8 )
      else
        face(s) = bnd%prim(s) + 0.5_R8 * rlimiter ( outer(s) - bnd%prim(s), bnd%prim(s) - bnd%inner(s), 2._R8, 2._R8 )
      end if
    end do

    if (bnd%f == 1) then
      call Flux_From_Riemann ( outer, face, bnd%area, Flux )
    else
      call Flux_From_Riemann ( face, outer, bnd%area, Flux )
    end if

  end subroutine Flux_Prescribed_State


  !> Flux of a wall (also the symmetry condition, and an inlet or outlet that the flow closes): the Riemann problem
  !> between the reconstructed state at the face and its mirror image. Only the momentum flux is not zero.
  subroutine Flux_Wall ( bnd, Flux )
    use MOSE_Q1D_Lib_Limiters, only: rlimiter
    implicit none
    type(Bound_t), intent(in) :: bnd
    real(R8), intent(out)     :: Flux(nprim)
    real(R8) :: ghost(nprim), face(nprim), mirror(nprim), Ftot(nprim), slope_in, slope_out, dist_in
    integer  :: s

    ghost = bnd%prim
    ghost(nu) = -bnd%prim(nu)
    dist_in = 0.5_R8 * (bnd%dl + bnd%dl_inner)

    do s = 1, nprim
      ! Slopes towards the face (mirror side) and towards the next cell
      slope_out = (ghost(s) - bnd%prim(s)) / bnd%dl
      slope_in  = (bnd%prim(s) - bnd%inner(s)) / dist_in
      if (bnd%f == 1) then
        face(s) = bnd%prim(s) - 0.5_R8 * bnd%dl * rlimiter ( -slope_in, -slope_out, 2._R8, 2._R8 )
      else
        face(s) = bnd%prim(s) + 0.5_R8 * bnd%dl * rlimiter ( slope_out, slope_in, 2._R8, 2._R8 )
      end if
    end do

    mirror = face
    mirror(nu) = -face(nu)

    if (bnd%f == 1) then
      call Flux_From_Riemann ( mirror, face, bnd%area, Ftot )
    else
      call Flux_From_Riemann ( face, mirror, bnd%area, Ftot )
    end if

    Flux = 0._R8
    Flux(nu) = Ftot(nu)

  end subroutine Flux_Wall

end module MOSE_Q1D_Lib_BC_Fluxes
