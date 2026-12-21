program MOSE_Q1D_program
#if defined (_OPENMP)
  use omp_lib
#endif
  use MOSE_Q1D_Advanced_Types_m, only: MOSE_Q1D_simulation_type
  use MOSE_Q1D_Config_Types_m,   only: obj_sim_param
  use MOSE_Q1D_Procedures_m,     only: MOSE_Q1D_type
  implicit none
  type(MOSE_Q1D_type)            :: solver
  type(MOSE_Q1D_simulation_type) :: simulation

#if defined (_OPENMP)
  !$omp parallel
  !$omp single
  obj_sim_param%nthreads = omp_get_num_threads()
  !$omp end single
  !$omp end parallel
  write(*,'(A,I0)') ' Parallel execution, OpenMP threads: ', obj_sim_param%nthreads
#else
  write(*,'(A)') ' Serial execution'
#endif

  call solver%setup( simulation )

  do while ( obj_sim_param%TODO < 3 )
    call solver%solve( simulation, Dummy_Function )
    call solver%postprocess( simulation )
  end do

contains

  !> Called at every Runge-Kutta stage, between the residual and the update: a place for user-defined operations
  subroutine Dummy_Function
  end subroutine Dummy_Function

end program MOSE_Q1D_program
