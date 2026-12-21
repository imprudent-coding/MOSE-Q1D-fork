!> Residual of the quasi-1D equations: convective fluxes through the faces, boundary fluxes, and the pressure force of
!> the walls of a duct of variable cross section
!>   d(U V)/dt + F(i) A(i) - F(i-1) A(i-1) = (0, p (A(i) - A(i-1)), 0)
module MOSE_Q1D_Mod_Fluxes
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use MOSE_Q1D_Advanced_Types_m
  use MOSE_Q1D_Global_m
  implicit none
  private
  public :: Assemble_Residual

contains

  subroutine Assemble_Residual ( domain )
    use MOSE_Q1D_Lib_Ghost,              only: Fill_Ghost_Cells
    use MOSE_Q1D_Lib_BC_Fluxes_Profile,  only: Fill_Ghost_Profile
    use MOSE_Q1D_Mod_BC_Fluxes,          only: BC_Fluxes
    implicit none
    type(MOSE_Q1D_domain_type), intent(inout) :: domain
    integer  :: b, f, i, ni
    logical  :: solve
    real(R8) :: p_wall

    call Fill_Ghost_Cells ( domain )
    do b = 1, domain%nb
      do f = 1, 2
        if (domain%blk(b)%bc(f)%type == 410) call Fill_Ghost_Profile ( domain%blk(b), f, domain%time )
      end do
    end do

    ! Faces of the interior scheme: the inner ones, and the ends that are connections or assigned states
    do b = 1, domain%nb
      ni = domain%blk(b)%ni
      !$omp parallel do default(shared) private(i, solve) schedule(static)
      do i = 0, ni
        solve = .true.
        if (i == 0)  solve = Scheme_Face(domain%blk(b)%bc(1)%type)
        if (i == ni) solve = Scheme_Face(domain%blk(b)%bc(2)%type)
        call Face_Flux ( domain%blk(b), b, i, solve )
      end do
      !$omp end parallel do
    end do

    call BC_Fluxes ( domain )

    do b = 1, domain%nb
      associate( blk => domain%blk(b) )
        !$omp parallel do default(shared) private(i, p_wall) schedule(static)
        do i = 1, blk%ni
          blk%r(:,i) = blk%F(:,i) - blk%F(:,i-1)
          p_wall = 0.5_R8 * ( blk%pf(2,i-1) + blk%pf(1,i) )
          blk%r(nu,i) = blk%r(nu,i) - p_wall * ( blk%A(i) - blk%A(i-1) )
        end do
        !$omp end parallel do
      end associate
    end do

  end subroutine Assemble_Residual


  pure logical function Scheme_Face ( bc_type )
    implicit none
    integer, intent(in) :: bc_type

    Scheme_Face = bc_type == 101 .or. bc_type == 201 .or. bc_type == 410

  end function Scheme_Face


  !> MUSCL reconstruction of the two states of face i (cells i, i+1) and, when solve, its flux times the area
  subroutine Face_Flux ( blk, b, i, solve )
    use MOSE_Q1D_Lib_Reconstruction, only: Reconstruction
    use MOSE_Q1D_Lib_BC_Fluxes,      only: Flux_From_Riemann
    use MOSE_Q1D_Finite_m,           only: Not_Finite
    use MOSE_Q1D_Stop_m,             only: Stop_All
    implicit none
    type(MOSE_Q1D_block_type), intent(inout) :: blk
    integer, intent(in) :: b, i
    logical, intent(in) :: solve
    real(R8) :: l0, l1, l2, lm, lp, sensor, L(nprim), R(nprim)
    integer  :: first, last
    character(len=200) :: msg

    ! With one cell, the stencil of an end face reaches no further than the ghost cells
    first = max(i-1, 1-gc)
    last  = min(i+2, blk%ni+gc)

    l0 = 0.5_R8 * ( blk%dl(first) + blk%dl(i) )
    l1 = 0.5_R8 * ( blk%dl(i) + blk%dl(i+1) )
    l2 = 0.5_R8 * ( blk%dl(i+1) + blk%dl(last) )
    lm = 0.5_R8 * blk%dl(i)
    lp = 0.5_R8 * blk%dl(i+1)

    ! The shock detector weighs the slopes of the reconstruction and, in the solvers that use it, the dissipation
    sensor = Face_Sensor(blk, i)
    call Reconstruction ( blk%P(:,first), blk%P(:,i), blk%P(:,i+1), blk%P(:,last), l0, l1, l2, lm, lp, sensor, L, R )

    blk%pf(1,i) = L(np)
    blk%pf(2,i) = R(np)
    if (.not. solve) return

    if ( L(np) <= 0._R8 .or. R(np) <= 0._R8 .or. any(Not_Finite(L)) .or. any(Not_Finite(R)) ) then
      write(msg,'(A,I0,A,I0,A,2ES12.4)') '[ERROR] non-physical state at face ', i, ' of block ', b, &
        ': pressures of the two sides ', L(np), R(np)
      call Stop_All(msg)
    end if

    call Flux_From_Riemann ( L, R, blk%A(i), blk%F(:,i), sensor )

  end subroutine Face_Flux


  !> Shock detector of face i: that of the cell before it (at a connection, the cell of the block across, so that both
  !> blocks compute the same flux); at an assigned state (410) on face 1, that of the first cell
  real(R8) function Face_Sensor ( blk, i ) result(sensor)
    use MOSE_Q1D_Config_Types_m,     only: obj_riemann
    use MOSE_Q1D_Lib_Shock_Detector, only: SD_Tramel, SD_Chen
    implicit none
    type(MOSE_Q1D_block_type), intent(in) :: blk
    integer, intent(in) :: i
    integer :: c

    sensor = 1._R8
    if (obj_riemann%sensor == 0) return
    c = i
    if (i == 0 .and. blk%bc(1)%type == 410) c = 1
    if (obj_riemann%sensor == 1) then
      sensor = SD_Tramel ( blk%P(np,c-1), blk%P(np,c), blk%P(np,c+1) )
    else
      sensor = SD_Chen ( blk%P(np,c-1), blk%P(np,c), blk%P(np,c+1) )
    end if

  end function Face_Sensor

end module MOSE_Q1D_Mod_Fluxes
