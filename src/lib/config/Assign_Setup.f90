!> From the values of input.ini to the solver: scheme, procedures and models
module MOSE_Q1D_Assign_Setup
  implicit none
  private
  public :: Assign_Setup

contains

  subroutine Assign_Setup ()
    use MOSE_Q1D_Config_Types_m, only: obj_time_scheme, obj_riemann
    use MOSE_Q1D_IO_Solution,    only: Setup_Input_Solution
    use MOSE_Q1D_Mod_Space,      only: Setup_Space_Scheme
    use MOSE_Q1D_Mod_Riemann,    only: Assign_Riemann_Solver
    use MOSE_Q1D_Lib_Chemistry,  only: Setup_Chemistry
    use MOSE_Q1D_Lib_Strang,     only: Setup_Strang_Splitting
    implicit none

    call Setup_Input_Solution ()

    ! Time integration
    select case (trim(obj_time_scheme%solver_type))
    case ('RK2')
      obj_time_scheme%n_RK = 2
      obj_time_scheme%description = 'Two-stage Runge-Kutta'
    case ('RK3')
      obj_time_scheme%n_RK = 3
      obj_time_scheme%description = 'Three-stage Runge-Kutta'
    case default
      obj_time_scheme%n_RK = 1
      obj_time_scheme%description = 'Explicit Euler'
    end select

    call Setup_Space_Scheme ()
    call Assign_Riemann_Solver ()

    ! Shock detector: the one asked for, else the one of the solver
    obj_riemann%sensor = 0
    select case (trim(obj_riemann%shock_detector))
    case ('Tramel')
      obj_riemann%sensor = 1
    case ('Chen')
      obj_riemann%sensor = 2
    case default
      ! the HLLC+ of Tramel and HLLE++ use the Tramel sensor, the solvers of Chen et al. the Chen one
      if (index(obj_riemann%name, 'Tramel') > 0) obj_riemann%sensor = 1
      if (index(obj_riemann%name, 'Chen') > 0) obj_riemann%sensor = 2
    end select

    call Setup_Chemistry ()
    call Setup_Strang_Splitting ()

  end subroutine Assign_Setup

end module MOSE_Q1D_Assign_Setup
