module MOSE_Q1D_Config_Types_m
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use MOSE_Q1D_Parameters_m
  implicit none
  private

  type :: basic_t
    character(len=llen) :: warning_message = 'none'
    character(len=llen) :: error_message   = 'none'
    character(len=llen) :: description     = 'none'
  end type basic_t

  type, extends(basic_t) :: simulation_parameters_t
    logical             :: newrun               !< New run (false: restart from the solution in OUTPUT)
    real(R8)            :: res_threshold        !< Residual convergence threshold, relative to the first iteration
    real(R8)            :: time_threshold       !< Maximum simulation time
    integer             :: iter_threshold       !< Maximum number of iterations
    character(len=clen) :: simulation_type      !< Equations (euler)
    integer             :: nthreads = 1
    integer             :: TODO = 1             !< 1: solve and postprocess; 2: go on; 3: end of the run
    integer             :: iter_from_call = 0
    real(R8)            :: time_from_call = 0._R8
    real(R8), allocatable :: residual(:)        !< Residual norms: rho, momentum, energy
    real(R8)            :: res_reference = 0._R8 !< Density residual of the first iteration
    real(R8)            :: started = 0._R8      !< Wall clock at the start of the run [s]
  end type simulation_parameters_t

  type, extends(basic_t) :: geometry_t
    character(len=llen) :: cross_section        !< round-y, round-z, rectangular
  end type geometry_t

  type, extends(basic_t) :: io_t
    character(len=llen) :: ini_format, sol_format
    integer             :: sol_diter, res_diter, shell_diter, ini_diter
    real(R8)            :: sol_dtime
    logical             :: sol_overwrite
    character(len=llen) :: sol_variables
    character(len=llen) :: ini_error            !< input.ini read again with an error: warn or stop
    character(len=llen) :: nameinit             !< Initial file name
    integer             :: unitRES = 0          !< Residual history unit
    integer             :: output_number = 0    !< Number of the last numbered solution
  end type io_t

  type, extends(basic_t) :: io_probes_t
    real(R8)            :: dtime
    integer             :: diter
    character(len=llen) :: file
    character(len=hlen) :: varnames
    integer             :: iloc(2)              !< Block and cell
    real(R8)            :: loc                  !< Abscissa [m]
  end type io_probes_t

  type, extends(basic_t) :: time_scheme_t
    character(len=llen) :: solver_type          !< euler, RK2, RK3
    real(R8)            :: cfl
    integer             :: rampa_cfl_iter       !< Iterations of the CFL ramp
    logical             :: time_accurate
    integer             :: n_RK = 1
    character(len=llen) :: integration_variables !< cons or prim
  end type time_scheme_t

  type, extends(basic_t) :: space_scheme_t
    character(len=llen) :: space_reconstruction !< MUSCL or first-order
    character(len=llen) :: flux_limiter
    character(len=llen) :: limiter_name = ''
    logical             :: second_order = .true.
  end type space_scheme_t

  type, extends(basic_t) :: riemann_t
    character(len=llen) :: solver               !< As input.ini gives it
    character(len=llen) :: name = ''            !< Its name in the set-up summary
    real(R8)            :: Mco                  !< Low-Mach cutoff Mach number
    character(len=llen) :: shock_detector       !< '', Tramel or Chen
    integer             :: sensor = 0           !< 0 none, 1 Tramel, 2 Chen
  end type riemann_t

  type, extends(basic_t) :: chemistry_t
    character(len=llen)   :: model              !< frozen, finite-rate, equilibrium
    character(len=llen)   :: ode_name
    integer               :: max_ode_steps
    logical               :: analytical_jacobian
    character(len=llen)   :: exclude_blocks_str
    integer               :: iopt(3) = 0
    real(R8), allocatable :: RT(:), AT(:)
    integer,  allocatable :: no_chem_list(:)
    character(len=llen)   :: mechanism_name
    logical               :: info_found = .false. !< INPUT/<prefix>chemistry-info.txt was opened
    logical               :: use_strang = .false.
    integer               :: imodel = 0         !< 0 none, 1 finite-rate, 2 equilibrium
    integer               :: N_strang = 1
    real(R8)              :: strangcoeff = 1._R8
  end type chemistry_t

  type(simulation_parameters_t), public  :: obj_sim_param
  type(geometry_t), public               :: obj_geometry
  type(io_t), public                     :: obj_io
  type(io_probes_t), allocatable, public :: obj_io_probes(:)
  type(basic_t), public                  :: obj_io_bc
  type(time_scheme_t), public            :: obj_time_scheme
  type(space_scheme_t), public           :: obj_space_scheme
  type(riemann_t), public                :: obj_riemann
  type(chemistry_t), public              :: obj_chemistry
  type(basic_t), public                  :: obj_thermo

end module MOSE_Q1D_Config_Types_m
