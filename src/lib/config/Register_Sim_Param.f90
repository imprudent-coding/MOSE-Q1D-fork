module MOSE_Q1D_Read_Sim_Param
  implicit none
  private
  public :: Register_Sim_Param

contains

  subroutine Register_Sim_Param()
    use MOSE_Q1D_Input_Registry
    use MOSE_Q1D_Config_Types_m, only: obj_sim_param
    use MOSE_Q1D_Parameters_m,   only: codename
    implicit none
    character(len=:), allocatable :: section

    section = trim(codename)//'-Parameters'
    call reg%add(section, 'newrun', obj_sim_param%newrun, 'true', 'Start a new simulation (false = restart)', &
                 'true , false', .false., KEY_START)
    call reg%add(section, 'res-threshold', obj_sim_param%res_threshold, '1e-10', &
                 'Residual convergence threshold, relative to the first iteration (steady runs only)', '> 0', .false., KEY_TAKEN)
    call reg%add(section, 'time-threshold', obj_sim_param%time_threshold, '1e30', 'Maximum simulation time', &
                 '> 0', .false., KEY_TAKEN)
    call reg%add(section, 'iter-threshold', obj_sim_param%iter_threshold, '1000000000', 'Maximum number of iterations', &
                 '> 0', .false., KEY_TAKEN)

  end subroutine Register_Sim_Param

end module MOSE_Q1D_Read_Sim_Param
