!> Data of a quasi-1D multiblock domain. A block is a row of cells i = 1..ni along x, with a cross section that varies
!> with x. Its two ends are face 1 (i = 0) and face 2 (i = ni), the face numbering of MOSE for the i direction.
module MOSE_Q1D_Advanced_Types_m
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use MOSE_Q1D_Series_Data_m, only: time_series_type
  implicit none

  !> Record of INPUT/bc.txt of one block end
  type :: MOSE_Q1D_bc_type
    integer  :: type = 0                 !< Boundary condition code (0: no record)
    ! Connection (101, 201)
    integer  :: bs = 0, fs = 0           !< Donor block and donor face
    ! Inlets and outlets
    real(R8) :: T = 0._R8                !< Temperature (total or static, by type) [K]
    real(R8) :: p = 0._R8                !< Pressure: total (401, 402, 407), static (405) or back pressure (406) [Pa]
    real(R8) :: p_back = 0._R8           !< Static pressure of the outflow part of a far field (407) [Pa]
    real(R8) :: g = 0._R8                !< Mass flux (403, 404) [kg/(m2 s)]
    real(R8) :: un = 0._R8               !< Normal velocity into the domain (408) [m/s]
    real(R8) :: mach = 0._R8             !< Mach number (405)
    real(R8) :: rel = 0._R8              !< Relaxation factor, in [0, 1]; 1: the value is imposed as given
    real(R8), allocatable :: massf(:)    !< Mass fractions of the entering gas
    type(time_series_type) :: series     !< Total pressure in time (402)
    ! Nozzle inlet (420): total state and switching pressures
    real(R8) :: p_sub = 0._R8, p_sup = 0._R8
    real(R8) :: p_shock = 0._R8, p_design = 0._R8, rho_design = 0._R8 !< From Nozzle_Design_State
    ! Time-dependent profile (410)
    real(R8), allocatable :: tab_time(:), tab_prim(:,:)
    logical  :: periodic = .false.
    ! Manifold (501)
    integer  :: gid = 0, role = 0        !< Group number; role 1 = outlet (feeds the manifold), 2 = inlet (fed by it)
    real(R8) :: K = 0._R8, mdot_ratio = 1._R8, p0_ratio = 1._R8, dh0 = 0._R8
  end type MOSE_Q1D_bc_type

  type :: MOSE_Q1D_block_type
    integer :: ni = 0                            !< Number of cells
    integer :: dir = 1                           !< +1: x grows with i; -1: x decreases with i
    real(R8), allocatable :: x(:)                !< Node abscissae (0:ni)
    real(R8), allocatable :: A(:)                !< Face areas (0:ni)
    real(R8), allocatable :: dl(:)               !< Cell lengths (1-gc:ni+gc)
    real(R8), allocatable :: vol(:)              !< Cell volumes (1:ni)
    real(R8), allocatable :: P(:,:)              !< Primitives (nprim, 1-gc:ni+gc); u is positive towards growing i
    real(R8), allocatable :: PO(:,:)             !< Primitives at the start of the time step (nprim, 1:ni)
    real(R8), allocatable :: r(:,:)              !< Residual (nprim, 1:ni)
    real(R8), allocatable :: dtlocal(:)          !< Cell time step (1:ni)
    real(R8), allocatable :: F(:,:)              !< Face fluxes times the area, towards growing i (nprim, 0:ni)
    real(R8), allocatable :: pf(:,:)             !< Reconstructed pressures of the two sides of the faces (2, 0:ni)
    type(MOSE_Q1D_bc_type)   :: bc(2)               !< Boundary records of the two ends
  end type MOSE_Q1D_block_type

  type :: MOSE_Q1D_domain_type
    integer  :: nb = 0                           !< Number of blocks
    type(MOSE_Q1D_block_type), allocatable :: blk(:)
    integer  :: iter = 0                         !< Iteration counter
    real(R8) :: time = 0._R8                     !< Physical time [s]
    real(R8) :: dtglobal = 0._R8                 !< Global time step [s]
  end type MOSE_Q1D_domain_type

  type :: MOSE_Q1D_simulation_type
    type(MOSE_Q1D_domain_type) :: domain
  end type MOSE_Q1D_simulation_type

end module MOSE_Q1D_Advanced_Types_m
