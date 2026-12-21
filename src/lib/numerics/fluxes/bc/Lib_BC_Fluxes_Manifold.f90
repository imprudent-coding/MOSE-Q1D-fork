!> Manifold (501): the block ends of a group are joined by a lumped plenum. The gas leaving through the outlet ends
!> (role 1), mixed, comes back through the inlet ends (role 2):
!>   inlet mass flux      g_in = mdot_ratio * mdot_out / A_in
!>   inlet total enthalpy h0_in = h0_out - dh0
!>   total pressures      p0_out = p0_in / p0_ratio + K q_out   (q: dynamic pressure), p_out = p0_out - q_out
module MOSE_Q1D_Lib_BC_Fluxes_Manifold
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use MOSE_Q1D_Advanced_Types_m
  use MOSE_Q1D_Global_m
  implicit none
  private
  public :: Manifold_Setup, Manifold_Gather, manifold, MANIFOLD_OUTLET, MANIFOLD_INLET

  integer, parameter :: MANIFOLD_OUTLET = 1   !< role of an end where the gas leaves the domain into the manifold
  integer, parameter :: MANIFOLD_INLET  = 2   !< role of an end where it comes back in

  type :: manifold_t
    integer  :: gid = 0, n_out = 0, n_in = 0
    logical  :: active = .false.      !< Gas leaves through the outlets and the group has an inlet
    real(R8) :: K = 0._R8, rel = 0._R8, mdot_ratio = 1._R8, p0_ratio = 1._R8, dh0 = 0._R8
    real(R8) :: p_out = 0._R8         !< Static pressure of the outlet ends
    real(R8) :: T0_in = 0._R8, g_in = 0._R8
    real(R8), allocatable :: massf_in(:)
    real(R8) :: mdot_out = 0._R8, mdot_in = 0._R8
  end type manifold_t

  type(manifold_t), allocatable :: manifold(:)

contains

  subroutine Manifold_Setup ( domain )
    use MOSE_Q1D_Stop_m, only: Stop_All
    implicit none
    type(MOSE_Q1D_domain_type), intent(in) :: domain
    integer :: b, f, m, n
    integer :: gids(2*domain%nb)
    character(len=200) :: msg

    if (allocated(manifold)) deallocate(manifold)
    n = 0
    do b = 1, domain%nb
      do f = 1, 2
        associate( bc => domain%blk(b)%bc(f) )
          if (bc%type /= 501) cycle
          if (bc%gid < 1 .or. (bc%role /= MANIFOLD_OUTLET .and. bc%role /= MANIFOLD_INLET)) then
            write(msg,'(A,I0,A,I0,A)') '[ERROR] bc.txt, block ', b, ' face ', f, &
              ': a manifold (501) needs a group id >= 1 and a role 1 (outlet) or 2 (inlet)'
            call Stop_All(msg)
          end if
          if (.not. any(gids(1:n) == bc%gid)) then
            n = n + 1
            gids(n) = bc%gid
          end if
        end associate
      end do
    end do

    allocate(manifold(n))
    do m = 1, n
      manifold(m)%gid = gids(m)
      allocate(manifold(m)%massf_in(nsc))
      manifold(m)%massf_in = 0._R8
    end do

    do b = 1, domain%nb
      do f = 1, 2
        associate( bc => domain%blk(b)%bc(f) )
          if (bc%type /= 501) cycle
          m = Group_Of(bc%gid)
          associate( g => manifold(m) )
            if (g%n_out + g%n_in == 0) then
              g%K = bc%K; g%rel = bc%rel; g%mdot_ratio = bc%mdot_ratio; g%p0_ratio = bc%p0_ratio; g%dh0 = bc%dh0
            else if (any(abs([g%K-bc%K, g%rel-bc%rel, g%mdot_ratio-bc%mdot_ratio, g%p0_ratio-bc%p0_ratio, &
                              g%dh0-bc%dh0]) > 1.e-12_R8)) then
              write(msg,'(A,I0,A)') '[ERROR] bc.txt: the records of manifold group ', bc%gid, &
                ' give different values of K, rel_fac, mdot_ratio, p0_ratio or dh0'
              call Stop_All(msg)
            end if
            if (bc%role == MANIFOLD_OUTLET) then
              g%n_out = g%n_out + 1
            else
              g%n_in = g%n_in + 1
            end if
          end associate
        end associate
      end do
    end do

    do m = 1, n
      if (manifold(m)%n_out == 0 .or. manifold(m)%n_in == 0) then
        write(msg,'(A,I0,A)') '[ERROR] bc.txt: manifold group ', manifold(m)%gid, &
          ' needs at least one outlet (role 1) and one inlet (role 2)'
        call Stop_All(msg)
      end if
    end do

  end subroutine Manifold_Setup


  integer function Group_Of ( gid )
    implicit none
    integer, intent(in) :: gid

    do Group_Of = 1, size(manifold)
      if (manifold(Group_Of)%gid == gid) return
    end do

  end function Group_Of


  !> State of every group from the end cells of its blocks
  subroutine Manifold_Gather ( domain )
    use FLINT_Lib_Thermodynamic, only: co_rotot_Rtot, f_tabT, h_tab
    implicit none
    type(MOSE_Q1D_domain_type), intent(in) :: domain
    integer  :: m, b, f, ic, s
    real(R8) :: A, sgn, un, rho, Rgas, T, g, q, qd, h
    real(R8) :: A_in, p_sum, g_sum, gqd_sum, mdot, h_sum, q_sum, T_sum, y(nsc), h0_in, q_in, p0_in

    if (.not. allocated(manifold)) return

    do m = 1, size(manifold)
      A_in = 0._R8; p_sum = 0._R8; g_sum = 0._R8; gqd_sum = 0._R8
      mdot = 0._R8; h_sum = 0._R8; q_sum = 0._R8; T_sum = 0._R8; y = 0._R8

      do b = 1, domain%nb
        do f = 1, 2
          associate( bc => domain%blk(b)%bc(f), blk => domain%blk(b) )
            if (bc%type /= 501) cycle
            if (bc%gid /= manifold(m)%gid) cycle
            ic = merge(1, blk%ni, f == 1)
            sgn = merge(-1._R8, 1._R8, f == 1)
            A = blk%A(merge(0, blk%ni, f == 1))
            call co_rotot_Rtot ( blk%P(1:nsc,ic), rho, Rgas )
            un = sgn * blk%P(nu,ic)       ! velocity out of the domain
            q  = 0.5_R8 * blk%P(nu,ic)**2
            qd = rho * q
            T  = blk%P(np,ic) / (rho * Rgas)
            if (bc%role == MANIFOLD_OUTLET) then
              if (un <= 0._R8) cycle
              g = rho * un
              h = 0._R8
              do s = 1, nsc
                h = h + blk%P(s,ic) / rho * f_tabT( T, s, h_tab )
              end do
              mdot  = mdot  + g * A
              h_sum = h_sum + g * (h + q) * A
              q_sum = q_sum + g * qd * A
              T_sum = T_sum + g * T * A
              y     = y     + g * blk%P(1:nsc,ic) / rho * A
            else
              g = rho * abs(un)
              A_in    = A_in + A
              p_sum   = p_sum + blk%P(np,ic) * A
              g_sum   = g_sum + g * A
              gqd_sum = gqd_sum + g * qd * A
            end if
          end associate
        end do
      end do

      associate( gr => manifold(m) )
        gr%mdot_out = mdot
        gr%active = mdot > 0._R8 .and. A_in > 0._R8
        q_in = 0._R8
        if (g_sum > 0._R8) q_in = gqd_sum / g_sum
        p0_in = 0._R8
        if (A_in > 0._R8) p0_in = p_sum / A_in
        if (gr%active) then
          y = y / mdot
          if (sum(y) > 0._R8) y = y / sum(y)
          gr%g_in = gr%mdot_ratio * mdot / A_in
          h0_in = h_sum / mdot - gr%dh0
          gr%T0_in = Total_Temperature ( h0_in, y, T_sum / mdot )
          gr%massf_in = y
          p0_in = p0_in + q_in
          gr%p_out = p0_in / gr%p0_ratio + gr%K * (q_sum / mdot) - q_sum / mdot
          gr%mdot_in = gr%g_in * A_in
        else
          gr%g_in = 0._R8
          gr%mdot_in = 0._R8
          gr%p_out = p0_in
        end if
      end associate
    end do

  end subroutine Manifold_Gather


  !> Temperature of total enthalpy h0 (the static enthalpy of a gas at rest)
  pure real(R8) function Total_Temperature ( h0, y, T_start ) result ( T )
    use FLINT_Lib_Thermodynamic, only: f_tabT, h_tab, cp_tab
    implicit none
    real(R8), intent(in) :: h0, y(:), T_start
    integer  :: it, s
    real(R8) :: F, dF, dT

    T = T_start
    do it = 1, 50
      F  = -h0
      dF = 0._R8
      do s = 1, size(y)
        F  = F  + y(s) * f_tabT ( T, s, h_tab )
        dF = dF + y(s) * f_tabT ( T, s, cp_tab )
      end do
      dT = F / dF
      T  = T - dT
      if ( abs(dT) <= 1.e-12_R8 * T_start ) exit
    end do

  end function Total_Temperature

end module MOSE_Q1D_Lib_BC_Fluxes_Manifold
