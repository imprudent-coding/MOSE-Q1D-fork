module MOSE_Q1D_Wrap_Setup
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use MOSE_Q1D_Advanced_Types_m
  use MOSE_Q1D_Config_Types_m
  use MOSE_Q1D_Global_m
  use Lib_ORION_data
  implicit none
  private
  public :: MOSE_Q1D_setup

  !> Solution file data: the mesh of the initial condition and the variables written
  type(ORION_data), public :: IOfield

contains

  subroutine MOSE_Q1D_setup ( simulation )
    use MOSE_Q1D_Read_Ini,            only: Read_Inifile
    use MOSE_Q1D_Load_Thermo,         only: Load_Thermo
    use MOSE_Q1D_Load_Chemistry,      only: Load_Chemistry
    use MOSE_Q1D_Assign_Setup,        only: Assign_Setup
    use MOSE_Q1D_IO_Solution,         only: Read_Solution, Setup_Output_Solution, restart_t
    use MOSE_Q1D_IO_BC,               only: Setup_BC, Print_BC_Summary
    use MOSE_Q1D_IO_Probes,           only: Setup_Probes, Drop_Rows_After
    use MOSE_Q1D_Mod_Allocate_Data,   only: Setup_Data_Structure
    use MOSE_Q1D_Lib_Ghost,           only: Setup_Ghost_Metrics, Fill_Ghost_Cells
    use MOSE_Q1D_Lib_BC_Fluxes_Manifold, only: Manifold_Setup
    use MOSE_Q1D_Mod_Timers,          only: Wall_Clock
    implicit none
    type(MOSE_Q1D_simulation_type), intent(inout) :: simulation
    type(restart_t) :: restart
    character(len=llen) :: history
    logical :: resume, has_error
    integer :: b

    call Print_Header ()

    write(*,'(A)') ' ========================================================================================='
    write(*,'(A)') ' Loading'
    write(*,'(A)') ' ========================================================================================='
    ! Tables of the gas
    call Load_Thermo ()
    call Report ('Thermodynamics', obj_thermo%error_message)
    call Load_Chemistry ()
    call Report ('Chemistry', obj_chemistry%error_message)
    nu = nsc + 1
    np = nu + 1
    nprim = np

    ! input.ini
    call Read_Inifile ()
    call Check_Input ()
    call Report ('Input file', 'none')

    call Assign_Setup ()
    call Stop_On_Errors ()

    ! Initial condition, or the solution to restart from
    call Read_Solution ( IOfield, restart )
    call Report ('Initial condition', 'none')
    call Setup_Data_Structure ( simulation%domain, IOfield )

    ! Boundary conditions
    call Setup_BC ( simulation%domain )
    call Report ('Boundary conditions', 'none')
    call Check_Exclude_Blocks ( simulation%domain%nb )
    call Setup_Ghost_Metrics ( simulation%domain )
    call Manifold_Setup ( simulation%domain )

    ! Where the run starts from
    resume = .false.
    simulation%domain%iter = 0
    simulation%domain%time = 0._R8
    obj_sim_param%time_from_call = 0._R8
    if (.not. obj_sim_param%newrun) then
      resume = restart%found .and. ( restart%steady .neqv. obj_time_scheme%time_accurate )
      if (obj_time_scheme%time_accurate) then
        if (.not. restart%steady) simulation%domain%time = restart%time   ! a transient from a steady solution: t = 0
      else if (restart%steady) then
        simulation%domain%iter = nint(restart%time)
      end if
      if (resume) then
        simulation%domain%iter       = restart%iteration
        obj_io%output_number         = restart%output_number
        obj_sim_param%time_from_call = restart%last_output_time
        obj_sim_param%res_reference  = restart%res_reference
      end if
      if (.not. obj_time_scheme%time_accurate .and. .not. (resume .and. restart%res_reference > 0._R8)) &
        obj_io%warning_message = '[WARNING] The restart solution holds no residual reference of a steady run: '// &
          'res-threshold is relative to the density residual of the first iteration of the restart.'
    end if
    obj_sim_param%iter_from_call = 0
    allocate(obj_sim_param%residual(3))
    obj_sim_param%residual = 0._R8

    call Fill_Ghost_Cells ( simulation%domain )

    ! Output: probes, solution, residual history
    call execute_command_line('mkdir -p OUTPUT')
    call Setup_Probes ( simulation%domain, obj_sim_param%newrun, resume )
    call Setup_Output_Solution ( IOfield )

    history = 'OUTPUT/'//trim(MOSE_Q1D_phase_prefix)//'residual-history.dat'
    if (obj_sim_param%newrun) then
      open(newunit=obj_io%unitRES, file=trim(history), status='replace', action='write')
    else
      if (resume) call Drop_Rows_After ( trim(history), 5, simulation%domain%iter, huge(1._R8) )
      open(newunit=obj_io%unitRES, file=trim(history), status='unknown', position='append', action='write')
    end if

    call Print_Info ()
    call Print_BC_Summary ( simulation%domain )
    call Print_Warnings ()

    obj_sim_param%TODO = 1
    obj_sim_param%started = Wall_Clock()

  contains

    !> A line of the loading summary; an error stops the run
    subroutine Report ( item, error_message )
      use MOSE_Q1D_Stop_m, only: Stop_All
      character(len=*), intent(in) :: item, error_message

      has_error = index(error_message,'ERROR') > 0
      if (has_error) then
        write(*,'(A,T35,A)') '   '//item, 'FAIL'
        call Stop_All(trim(error_message))
      end if
      write(*,'(A,T35,A)') '   '//item, 'OK'

    end subroutine Report

    subroutine Check_Input ()
      use MOSE_Q1D_Input_Registry, only: Validate_Registry
      use MOSE_Q1D_Stop_m,         only: Stop_All
      character(len=1024) :: out

      out = Validate_Registry()
      if (index(out,'ERROR') > 0) call Stop_All(trim(out))

    end subroutine Check_Input

    subroutine Stop_On_Errors ()
      use MOSE_Q1D_Stop_m, only: Stop_All

      if (index(obj_riemann%error_message,'ERROR') > 0)     call Stop_All(trim(obj_riemann%error_message))
      if (index(obj_space_scheme%error_message,'ERROR') > 0) call Stop_All(trim(obj_space_scheme%error_message))
      if (index(obj_chemistry%error_message,'ERROR') > 0)    call Stop_All(trim(obj_chemistry%error_message))

    end subroutine Stop_On_Errors

    subroutine Check_Exclude_Blocks ( nb )
      use MOSE_Q1D_Stop_m, only: Stop_All
      integer, intent(in) :: nb

      if (.not. allocated(obj_chemistry%no_chem_list)) return
      if (any(obj_chemistry%no_chem_list > nb)) &
        call Stop_All('[ERROR] input.ini: exclude-blocks names a block that the mesh does not have')

    end subroutine Check_Exclude_Blocks

    subroutine Print_Header ()

      write(*,*)
      write(*,'(A)') ' ========================================================================================='
      write(*,'(A)') '   MOSE-Q1D  -  quasi-1D solver of the Euler equations for reacting gas mixtures'
      write(*,'(A)') ' ========================================================================================='

    end subroutine Print_Header

    subroutine Print_Info ()
      use FLINT_Lib_Thermodynamic, only: species_names

      write(*,'(A)') ' ========================================================================================='
      write(*,'(A)') ' Set-up'
      write(*,'(A)') ' ========================================================================================='
      write(*,'(A,A)')     ' Initial file          --> ', trim(obj_io%nameinit)
      write(*,'(A,I0)')    ' Blocks                --> ', simulation%domain%nb
      write(*,'(A,I0)')    ' Cells                 --> ', sum([(simulation%domain%blk(b)%ni, b=1,simulation%domain%nb)])
      write(*,'(A,A)')     ' Cross section         --> ', trim(obj_geometry%cross_section)
      write(*,'(A,I0,A,*(1X,A))') ' Species               --> ', nsc, ':', (trim(species_names(b)), b=1,nsc)
      write(*,'(A,A)')     ' Chemistry             --> ', trim(obj_chemistry%model)
      write(*,'(A,A)')     ' Time integration      --> ', trim(obj_time_scheme%description)
      write(*,'(A,L1)')    ' Time accurate         --> ', obj_time_scheme%time_accurate
      write(*,'(A,A)')     ' Integration variables --> ', trim(obj_time_scheme%integration_variables)
      write(*,'(A,F0.3)')  ' CFL                   --> ', obj_time_scheme%cfl
      write(*,'(A,A,1X,A)') ' Space reconstruction  --> ', trim(obj_space_scheme%description), &
        trim(obj_space_scheme%limiter_name)
      write(*,'(A,A)')     ' Riemann solver        --> ', trim(obj_riemann%name)

    end subroutine Print_Info

    subroutine Print_Warnings ()

      call Warn(obj_io%warning_message)
      call Warn(obj_space_scheme%warning_message)
      call Warn(obj_riemann%warning_message)
      call Warn(obj_chemistry%warning_message)

    end subroutine Print_Warnings

    subroutine Warn ( message )
      character(len=*), intent(in) :: message

      if (index(message,'WARNING') > 0) write(*,'(A)') ' '//trim(message)

    end subroutine Warn

  end subroutine MOSE_Q1D_setup

end module MOSE_Q1D_Wrap_Setup
