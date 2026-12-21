!> Boundary fluxes of the two ends of every block
module MOSE_Q1D_Mod_BC_Fluxes
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use MOSE_Q1D_Advanced_Types_m
  use MOSE_Q1D_Global_m
  implicit none
  private
  public :: BC_Fluxes

contains

  !> Replaces, in the face fluxes F(:,0) and F(:,ni) of every block, the flux of each end that is not a connection nor an
  !> assigned state: those two are fluxes of the interior scheme on the ghost cells
  subroutine BC_Fluxes ( domain )
    use MOSE_Q1D_Lib_BC_Fluxes_Manifold, only: Manifold_Gather
    implicit none
    type(MOSE_Q1D_domain_type), intent(inout) :: domain
    integer :: b, f

    call Manifold_Gather ( domain )

    do b = 1, domain%nb
      do f = 1, 2
        select case (domain%blk(b)%bc(f)%type)
        case (101, 201, 410)
          cycle
        case default
          call End_Flux ( domain%blk(b), f, domain%time, domain%blk(b)%F(:, merge(0, domain%blk(b)%ni, f == 1)) )
        end select
      end do
    end do

  end subroutine BC_Fluxes


  subroutine End_Flux ( blk, f, time, Flux )
    use MOSE_Q1D_Lib_BC_Fluxes
    use MOSE_Q1D_Lib_BC_Fluxes_Inflow
    use MOSE_Q1D_Lib_BC_Fluxes_Outflow
    use MOSE_Q1D_Lib_BC_Fluxes_Inflow_Nozzle, only: Inlet_Nozzle
    use MOSE_Q1D_Lib_BC_Fluxes_Manifold,      only: manifold, MANIFOLD_OUTLET
    implicit none
    type(MOSE_Q1D_block_type), intent(inout) :: blk
    integer, intent(in)     :: f
    real(R8), intent(in)    :: time
    real(R8), intent(inout) :: Flux(nprim)
    type(Bound_t) :: bnd
    real(R8) :: p0
    logical  :: open
    integer  :: m

    call Get_Bound ( blk, f, bnd )
    open = .true.

    associate( bc => blk%bc(f) )
      select case (bc%type)
      case (300) ! symmetry, wall
        call Flux_Wall ( bnd, Flux )
      case (400) ! extrapolation
        call Extrapolation ( bnd, Flux )
      case (401) ! inlet: T0, p0
        call Inlet_Stagnation ( bnd, bc%T, bc%p, bc%massf, Flux, open )
      case (402) ! inlet: T0, p0 in time
        p0 = bc%series%update(time)
        call Inlet_Stagnation ( bnd, bc%T, p0, bc%massf, Flux, open )
      case (403) ! inlet: T0, mass flux
        call Inlet_MassFlux_T0 ( bnd, bc%T, bc%g, bc%massf, Flux, open )
      case (404) ! inlet: T, mass flux
        call Inlet_MassFlux_T ( bnd, bc%T, bc%g, bc%rel, bc%massf, Flux, open )
      case (405) ! inlet: supersonic
        call Inlet_Supersonic ( bnd, bc%mach, bc%T, bc%p, bc%rel, bc%massf, Flux, open )
      case (406) ! outlet
        call Outlet ( bnd, bc%p, bc%rel, Flux, open )
      case (407) ! ambient: T0, p0, back pressure
        call Far_Field ( bnd, bc%T, bc%p, bc%p_back, bc%massf, Flux )
      case (408) ! inlet: T, velocity
        call Inlet_Velocity_T ( bnd, bc%T, bc%un, bc%rel, bc%massf, Flux, open )
      case (420) ! nozzle inlet
        call Inlet_Nozzle ( bnd, bc%T, bc%p, bc%p_sub, bc%p_shock, bc%g, bc%p_design, bc%rho_design, bc%massf, Flux, open )
      case (501) ! manifold
        do m = 1, size(manifold)
          if (manifold(m)%gid == bc%gid) exit
        end do
        if (bc%role == MANIFOLD_OUTLET) then
          call Outlet ( bnd, manifold(m)%p_out, bc%rel, Flux, open )
        else if (manifold(m)%active) then
          call Inlet_MassFlux_T0 ( bnd, manifold(m)%T0_in, manifold(m)%g_in, manifold(m)%massf_in, Flux, open )
        else
          open = .false.
        end if
      end select
    end associate

    ! An inlet or outlet that the flow closes is a wall
    if (.not. open) call Flux_Wall ( bnd, Flux )

  end subroutine End_Flux

end module MOSE_Q1D_Mod_BC_Fluxes
