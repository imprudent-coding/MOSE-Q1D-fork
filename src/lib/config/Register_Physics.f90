module MOSE_Q1D_Read_Physics
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use MOSE_Q1D_Parameters_m, only: codename
  use MOSE_Q1D_Config_Types_m, only: obj_chemistry, obj_sim_param
  use MOSE_Q1D_Input_Registry
  implicit none
  private
  public :: Register_Physics

contains

  subroutine Register_Physics()
    use MOSE_Q1D_Global_m, only: nsc
    implicit none
    character(len=:), allocatable :: section

    section = trim(codename)//'-Physics'
    call reg%add(section, 'equations', obj_sim_param%simulation_type, 'euler', 'Gas dynamics equations', &
                 'euler', .false., KEY_FIXED)
    call reg%add(section, 'chemistry', obj_chemistry%model, 'frozen', 'Chemistry model', &
                 'frozen, finite-rate, equilibrium', .false., KEY_FIXED)

    section = trim(codename)//'-Chemistry'
    call reg%add(section, 'exclude-blocks', obj_chemistry%exclude_blocks_str, 'none', &
                 'Blocks to exclude from chemistry (finite-rate and equilibrium)', '', .false., KEY_FIXED)
    call reg%add(section, 'ode-solver', obj_chemistry%ode_name, 'H-radau5', 'ODE solver for chemistry', &
                 'H-radau5, H-rodas, H-sdirk4, H-dopri5, '// &
                 'radau2a, lobatto3c, gauss, radau1a, '// &
                 'ros2, ros3, ros4, rodas3, rodas4, '// &
                 'sdirk2a, sdirk2b, sdirk3a, sdirk4a, sdirk4b, '// &
                 'dodesol', .false., KEY_FIXED)
    call reg%add(section, 'ode-max-steps', obj_chemistry%max_ode_steps, '100000', 'Maximum ODE integration steps', &
                 '> 0', .false., KEY_FIXED)
    call reg%add(section, 'ode-analytical-jacobian', obj_chemistry%analytical_jacobian, '.false.', &
                 'Use the mechanism analytical Jacobian instead of finite differences', 'logical', .false., KEY_FIXED)
    call reg%add(section, 'ode-relative-tol-species', obj_chemistry%RT(1:nsc), '1e-5', &
                 'ODE relative tolerance for species', '> 0', .false., KEY_FIXED)
    call reg%add(section, 'ode-relative-tol-temperature', obj_chemistry%RT(nsc+1), '1e-5', &
                 'ODE relative tolerance for temperature', '> 0', .false., KEY_FIXED)
    call reg%add(section, 'ode-absolute-tol-species', obj_chemistry%AT(1:nsc), '1e-5', &
                 'ODE absolute tolerance for species', '> 0', .false., KEY_FIXED)
    call reg%add(section, 'ode-absolute-tol-temperature', obj_chemistry%AT(nsc+1), '1e-5', &
                 'ODE absolute tolerance for temperature', '> 0', .false., KEY_FIXED)

  end subroutine Register_Physics

end module MOSE_Q1D_Read_Physics
