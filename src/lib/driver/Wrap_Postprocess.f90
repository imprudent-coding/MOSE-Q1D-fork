module MOSE_Q1D_Wrap_Postprocess
  use iso_fortran_env, only: I4 => int32, R8 => real64
  implicit none
  private
  public :: MOSE_Q1D_postprocess

contains

  !> Histories, shell line and solutions of the step; at the end of the run, the final solution
  subroutine MOSE_Q1D_postprocess ( simulation )
    use MOSE_Q1D_Advanced_Types_m
    use MOSE_Q1D_Config_Types_m
    use MOSE_Q1D_Global_m
    use MOSE_Q1D_Wrap_Setup,  only: IOfield
    use MOSE_Q1D_IO_Solution, only: Write_Solution
    use MOSE_Q1D_IO_Probes,   only: Write_Probes_Data, Close_Probes
    use MOSE_Q1D_Read_Ini,    only: Read_Inifile_Runtime
    use MOSE_Q1D_Mod_Timers,  only: Wall_Clock
    use ir_precision,      only: str
    implicit none
    type(MOSE_Q1D_simulation_type), intent(inout) :: simulation
    character(len=llen) :: solfile
    logical :: finished, by_iter, by_time

    associate( domain => simulation%domain )

      finished = obj_sim_param%TODO == 3

      if (mod(domain%iter, obj_io%res_diter) == 0) then
        write(obj_io%unitRES,'(I8,E20.10,3E20.10)') domain%iter, domain%time, obj_sim_param%residual
        flush(obj_io%unitRES)
      end if

      call Write_Probes_Data ( domain )

      if (finished .or. mod(domain%iter, obj_io%shell_diter) == 0) then
        if (obj_time_scheme%time_accurate) then
          write(*,"('MOSE-Q1D | Iter =', i9, ' | Time =', E13.6, ' | Delta t =', E13.6)") &
            obj_sim_param%iter_from_call, domain%time, domain%dtglobal
        else
          write(*,"('MOSE-Q1D | Iter =', i9, ' | Global iter =', i9, ' | Density residual =', E13.6)") &
            obj_sim_param%iter_from_call, domain%iter, obj_sim_param%residual(1)
        end if
      end if

      ! Solution due at this step (sol-diter, sol-dtime) or at the end of the run
      solfile = trim(MOSE_Q1D_phase_prefix)//'field'
      by_iter = mod(domain%iter, obj_io%sol_diter) == 0
      by_time = domain%time >= obj_sim_param%time_from_call + obj_io%sol_dtime
      if (by_iter .or. by_time) then
        obj_io%output_number = obj_io%output_number + 1
        if (by_time) obj_sim_param%time_from_call = domain%time
        if (.not. obj_io%sol_overwrite) then
          write(*,'(A)') ' ... writing solution '//trim(str(.true.,obj_io%output_number))
          call Write_Solution ( domain, IOfield, trim(solfile)//trim(str(.true.,obj_io%output_number)) )
        else if (.not. finished) then
          write(*,'(A)') ' ... writing solution'
          call Write_Solution ( domain, IOfield, trim(solfile) )
        end if
      end if

      if (finished) then
        write(*,'(A)') ' ... writing final solution'
        call Write_Solution ( domain, IOfield, trim(solfile) )
        call Close_Probes ()
        close(obj_io%unitRES)
        write(*,'(A,F0.3,A)') ' MOSE-Q1D completed in ', Wall_Clock() - obj_sim_param%started, ' s'
      else if (mod(domain%iter, obj_io%ini_diter) == 0) then
        call Read_Inifile_Runtime ( domain%iter )
      end if

    end associate

  end subroutine MOSE_Q1D_postprocess

end module MOSE_Q1D_Wrap_Postprocess
