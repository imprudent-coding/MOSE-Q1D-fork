!> Blocks of the domain from the initial condition: a structured grid of one cell in j and k, whose nodes give the
!> abscissae and the cross-section areas, and the variables rho(1..nsc), u, v, w, p at the cell centres
module MOSE_Q1D_Mod_Allocate_Data
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use MOSE_Q1D_Advanced_Types_m
  use MOSE_Q1D_Global_m
  use MOSE_Q1D_Stop_m,   only: Stop_All
  use MOSE_Q1D_Finite_m, only: Not_Finite
  implicit none
  private
  public :: Setup_Data_Structure

contains

  subroutine Setup_Data_Structure ( domain, IOfield )
    use Lib_ORION_data
    use ir_precision, only: str
    implicit none
    type(MOSE_Q1D_domain_type), intent(inout) :: domain
    type(ORION_data), intent(in) :: IOfield
    character(len=:), allocatable :: where_
    integer :: b, i, ni

    domain%nb = size(IOfield%block)
    allocate(domain%blk(domain%nb))

    do b = 1, domain%nb
      where_ = '[ERROR] block '//trim(str(.true.,b))//' of the initial condition: '
      ni = IOfield%block(b)%Ni
      if (ni < 1 .or. IOfield%block(b)%Nj /= 1 .or. IOfield%block(b)%Nk /= 1) &
        call Stop_All(where_//'a quasi-1D block has one cell in j and in k')
      if (.not. allocated(IOfield%block(b)%vars)) call Stop_All(where_//'it has no variables')
      if (size(IOfield%block(b)%vars,1) < nsc+4) &
        call Stop_All(where_//'the variables rho(1..nsc), u, v, w, p are needed (nsc is that of phase.txt)')
      call Setup_Block ( domain%blk(b), IOfield%block(b)%mesh, IOfield%block(b)%vars, where_ )
    end do

  end subroutine Setup_Data_Structure


  subroutine Setup_Block ( blk, mesh, vars, where_ )
    use MOSE_Q1D_Config_Types_m, only: obj_geometry
    implicit none
    type(MOSE_Q1D_block_type), intent(inout) :: blk
    real(R8), allocatable, intent(in) :: mesh(:,:,:,:)
    real(R8), allocatable, intent(in) :: vars(:,:,:,:)
    character(len=*), intent(in) :: where_
    real(R8), parameter :: pi = 4._R8*atan(1._R8)
    real(R8) :: r_mean, x_(0:size(mesh,2)-1)
    integer  :: i, ni, j0, k0

    ni = size(mesh,2) - 1
    j0 = lbound(mesh,3)
    k0 = lbound(mesh,4)
    blk%ni = ni
    allocate(blk%x(0:ni), blk%A(0:ni), blk%dl(1-gc:ni+gc), blk%vol(1:ni))
    allocate(blk%P(nprim,1-gc:ni+gc), blk%PO(nprim,1:ni), blk%r(nprim,1:ni), blk%dtlocal(1:ni))
    allocate(blk%F(nprim,0:ni), blk%pf(2,0:ni))

    x_ = mesh(1, lbound(mesh,2):ubound(mesh,2), j0, k0)
    blk%x(0:ni) = x_
    blk%dir = 1
    if (blk%x(ni) < blk%x(0)) blk%dir = -1
    do i = 1, ni
      blk%dl(i) = blk%dir * (blk%x(i) - blk%x(i-1))
      if (Not_Finite(blk%dl(i)) .or. blk%dl(i) <= 0._R8) &
        call Stop_All(where_//'the abscissae of the nodes must be strictly monotonic')
    end do
    blk%dl(1-gc:0) = blk%dl(1)
    blk%dl(ni+1:ni+gc) = blk%dl(ni)

    do i = 0, ni
      associate( y => mesh(2, lbound(mesh,2)+i, :, :), z => mesh(3, lbound(mesh,2)+i, :, :) )
        select case (trim(obj_geometry%cross_section))
        case ('round-y')   ! a circle whose radius is the largest |y| of the section
          blk%A(i) = pi * maxval(abs(y))**2
        case ('round-z')
          blk%A(i) = pi * maxval(abs(z))**2
        case ('rectangular')
          blk%A(i) = (maxval(y) - minval(y)) * (maxval(z) - minval(z))
        end select
      end associate
      if (Not_Finite(blk%A(i)) .or. blk%A(i) <= 0._R8) &
        call Stop_All(where_//'the cross-section area of a node is not positive (check [MOSE-Q1D-Geometry] cross-section)')
    end do

    do i = 1, ni
      r_mean = 0.5_R8 * ( sqrt(blk%A(i-1)/pi) + sqrt(blk%A(i)/pi) )
      blk%vol(i) = blk%dl(i) * pi * r_mean**2
    end do

    blk%P = 0._R8
    do i = 1, ni
      blk%P(1:nsc,i) = vars(1:nsc,i,1,1)
      blk%P(nu,i)    = blk%dir * vars(nsc+1,i,1,1)
      blk%P(np,i)    = vars(nsc+4,i,1,1)
      if (any(Not_Finite(blk%P(:,i)))) call Stop_All(where_//'a value is not finite (NaN or infinity)')
      if (any(blk%P(1:nsc,i) < 0._R8) .or. sum(blk%P(1:nsc,i)) <= 0._R8 .or. blk%P(np,i) <= 0._R8) &
        call Stop_All(where_//'the densities and the pressure must be positive')
    end do
    do i = 1, gc
      blk%P(:,1-i)  = blk%P(:,1)
      blk%P(:,ni+i) = blk%P(:,ni)
    end do
    blk%PO = blk%P(:,1:ni)
    blk%r = 0._R8
    blk%F = 0._R8
    blk%pf = 0._R8
    blk%dtlocal = 0._R8

  end subroutine Setup_Block

end module MOSE_Q1D_Mod_Allocate_Data
