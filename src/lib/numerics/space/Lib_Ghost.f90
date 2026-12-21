!> Ghost cells of the two ends of every block
module MOSE_Q1D_Lib_Ghost
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use MOSE_Q1D_Advanced_Types_m
  use MOSE_Q1D_Global_m
  implicit none
  private
  public :: Fill_Ghost_Cells, Setup_Ghost_Metrics

contains

  !> Lengths of the ghost cells: those of the donor cells across a connection, else those of the end cell
  subroutine Setup_Ghost_Metrics(domain)
    implicit none
    type(MOSE_Q1D_domain_type), intent(inout) :: domain
    integer :: b, f, l, ig

    do b = 1, domain%nb
      do f = 1, 2
        do l = 1, gc
          associate( blk => domain%blk(b) )
            ig = merge(1 - l, blk%ni + l, f == 1)
            select case (blk%bc(f)%type)
            case (101, 201)
              blk%dl(ig) = domain%blk(blk%bc(f)%bs)%dl(Donor_Cell(domain%blk(blk%bc(f)%bs)%ni, blk%bc(f)%fs, l))
            case default
              blk%dl(ig) = blk%dl(merge(1, blk%ni, f == 1))
            end select
          end associate
        end do
      end do
    end do

  end subroutine Setup_Ghost_Metrics


  !> Cell l (1, 2) counted from face fs of a block of ni cells
  pure integer function Donor_Cell(ni, fs, l)
    implicit none
    integer, intent(in) :: ni, fs, l

    Donor_Cell = merge(min(l, ni), max(ni + 1 - l, 1), fs == 1)

  end function Donor_Cell


  subroutine Fill_Ghost_Cells(domain)
    implicit none
    type(MOSE_Q1D_domain_type), intent(inout) :: domain
    integer :: b, f, l, ig, is, ic

    do b = 1, domain%nb
      do f = 1, 2
        select case (domain%blk(b)%bc(f)%type)

        case (101, 201) ! connection: the cells of the donor
          associate( bs => domain%blk(b)%bc(f)%bs, fs => domain%blk(b)%bc(f)%fs )
            do l = 1, gc
              ig = merge(1 - l, domain%blk(b)%ni + l, f == 1)
              is = Donor_Cell(domain%blk(bs)%ni, fs, l)
              domain%blk(b)%P(:,ig) = domain%blk(bs)%P(:,is)
              ! Two ends of the same kind: the blocks run in opposite senses
              if (fs == f) domain%blk(b)%P(nu,ig) = -domain%blk(bs)%P(nu,is)
            end do
          end associate

        case (300) ! symmetry: the mirrored cells
          do l = 1, gc
            ig = merge(1 - l, domain%blk(b)%ni + l, f == 1)
            ic = Donor_Cell(domain%blk(b)%ni, f, l)
            domain%blk(b)%P(:,ig) = domain%blk(b)%P(:,ic)
            domain%blk(b)%P(nu,ig) = -domain%blk(b)%P(nu,ic)
          end do

        case (400) ! extrapolation
          call Ghost_Extrapolation(domain%blk(b), f)

        case (410) ! time-dependent profile: filled by Fill_Ghost_Profile
          cycle

        case (408, 501) ! velocity inlet and manifold: quadratic extrapolation
          call Ghost_Quadratic(domain%blk(b), f)
        case default ! inlets and outlets: zero gradient
          ic = merge(1, domain%blk(b)%ni, f == 1)
          do l = 1, gc
            ig = merge(1 - l, domain%blk(b)%ni + l, f == 1)
            domain%blk(b)%P(:,ig) = domain%blk(b)%P(:,ic)
          end do

        end select
      end do
    end do

  end subroutine Fill_Ghost_Cells


  !> q(ghost) = 3 q1 - 3 q2 + q3 along the line of the last three states; zero gradient in a block of less than 3 cells
  subroutine Ghost_Quadratic(blk, f)
    implicit none
    type(MOSE_Q1D_block_type), intent(inout) :: blk
    integer, intent(in) :: f
    integer :: l, ig, step

    step = merge(1, -1, f == 1)
    do l = 1, gc
      ig = merge(1 - l, blk%ni + l, f == 1)
      if (blk%ni < 3) then
        blk%P(:,ig) = blk%P(:,merge(1, blk%ni, f == 1))
      else
        blk%P(:,ig) = 3._R8*blk%P(:,ig+step) - 3._R8*blk%P(:,ig+2*step) + blk%P(:,ig+3*step)
      end if
    end do

  end subroutine Ghost_Quadratic


  !> Linear extrapolation from the two end cells of the mass fractions, pressure, temperature and velocity. Pressure,
  !> temperature and mass fractions are bounded: a ghost value keeps the sign of the end value and stays between half
  !> and twice it.
  subroutine Ghost_Extrapolation(blk, f)
    use FLINT_Lib_Thermodynamic, only: co_rotot_Rtot, f_Rtot
    implicit none
    type(MOSE_Q1D_block_type), intent(inout) :: blk
    integer, intent(in) :: f
    integer  :: c(2), l, s, ig
    real(R8) :: rho(2), Rgas(2), T(2), Y(nsc,2), u(2), YG(nsc,2), TG(2), pG(2), uG(2), sx, rhoG

    c(1) = merge(1, blk%ni, f == 1)
    c(2) = c(1)
    if (blk%ni > 1) c(2) = c(1) + merge(1, -1, f == 1)
    sx = 2._R8*blk%dl(c(1)) / (blk%dl(c(1)) + blk%dl(c(2)))

    do l = 1, 2
      call co_rotot_Rtot ( blk%P(1:nsc,c(l)), rho(l), Rgas(l) )
      T(l) = blk%P(np,c(l)) / ( rho(l) * Rgas(l) )
      Y(:,l) = blk%P(1:nsc,c(l)) / rho(l)
      u(l) = blk%P(nu,c(l))
    end do

    do s = 1, nsc
      call Bounded_Extrapolation ( Y(s,1), Y(s,2), sx, YG(s,1), YG(s,2) )
    end do
    YG(:,1) = YG(:,1) / sum( YG(:,1) )
    YG(:,2) = YG(:,2) / sum( YG(:,2) )
    call Bounded_Extrapolation ( blk%P(np,c(1)), blk%P(np,c(2)), sx, pG(1), pG(2) )
    call Bounded_Extrapolation ( T(1), T(2), sx, TG(1), TG(2) )
    uG(1) = u(1) + sx * ( u(1) - u(2) )
    uG(2) = u(1) + 2._R8 * sx * ( u(1) - u(2) )

    do l = 1, 2
      ig = merge(1 - l, blk%ni + l, f == 1)
      rhoG = pG(l) / ( f_Rtot ( YG(:,l) ) * TG(l) )
      blk%P(1:nsc,ig) = YG(:,l) * rhoG
      blk%P(nu,ig) = uG(l)
      blk%P(np,ig) = pG(l)
    end do

  end subroutine Ghost_Extrapolation


  pure subroutine Bounded_Extrapolation ( q1, q2, sx, g1, g2 )
    implicit none
    real(R8), intent(in)  :: q1, q2, sx
    real(R8), intent(out) :: g1, g2
    real(R8) :: d, b

    d = q1 - q2
    b = huge(1._R8)
    if ( q1 * d > 0._R8 ) then
      b = q1 / d                    ! away from zero: |g| <= 2 |q1|
    elseif ( q1 * d < 0._R8 ) then
      b = -0.5_R8 * q1 / d          ! towards zero: |g| >= |q1|/2
    elseif ( abs(d) > 0._R8 ) then
      b = 0._R8                     ! q1 = 0
    end if
    g1 = q1 + min ( sx, b ) * d
    g2 = q1 + 2._R8 * min ( sx, 0.5_R8 * b ) * d

  end subroutine Bounded_Extrapolation

end module MOSE_Q1D_Lib_Ghost
