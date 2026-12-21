module MOSE_Q1D_Wrap_Solve
  use iso_fortran_env, only: I4 => int32, R8 => real64
  implicit none
  private
  public :: MOSE_Q1D_solve

contains

  !> One step, its residual, and whether the run ends
  subroutine MOSE_Q1D_solve ( simulation, External_Function )
    use MOSE_Q1D_Advanced_Types_m,  only: MOSE_Q1D_simulation_type
    use MOSE_Q1D_Config_Types_m,    only: obj_sim_param, obj_time_scheme, obj_io
    use MOSE_Q1D_Mod_Explicit,      only: Explicit_Step
    use MOSE_Q1D_Mod_Diagnostic,    only: Compute_Residual_Norm
    implicit none
    type(MOSE_Q1D_simulation_type), intent(inout) :: simulation
    external :: External_Function
    logical :: first, finished

    call Explicit_Step ( simulation%domain, External_Function )

    first = obj_sim_param%iter_from_call == 1
    if (first .or. mod(simulation%domain%iter, obj_io%res_diter) == 0) then
      call Compute_Residual_Norm ( simulation%domain, obj_sim_param%residual )
      if (first .and. obj_sim_param%res_reference <= 0._R8) obj_sim_param%res_reference = obj_sim_param%residual(1)
    end if

    ! res-threshold is a convergence test of steady runs: it does not end a time-accurate one
    finished = obj_sim_param%iter_from_call >= obj_sim_param%iter_threshold
    if (.not. obj_time_scheme%time_accurate) &
      finished = finished .or. obj_sim_param%residual(1) <= obj_sim_param%res_threshold * obj_sim_param%res_reference
    finished = finished .or. simulation%domain%time >= obj_sim_param%time_threshold

    obj_sim_param%TODO = merge(3, 1, finished)

  end subroutine MOSE_Q1D_solve

end module MOSE_Q1D_Wrap_Solve
