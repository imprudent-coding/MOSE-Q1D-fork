module MOSE_Q1D_Read_IO
  use MOSE_Q1D_Input_Registry
  use MOSE_Q1D_Config_Types_m
  use MOSE_Q1D_Parameters_m, only: codename
  implicit none
  private
  public :: Register_IO_Fields, Register_Probes

contains

  subroutine Register_IO_Fields()
    implicit none
    character(len=:), allocatable :: section

    section = trim(codename)//'-IO'
    call reg%add(section, 'ic-format', obj_io%ini_format, 'tecplot ascii', 'Initial condition (INPUT/ic.*) format', &
                 'tecplot ascii, tecplot binary, vtk ascii, vtk raw', .false., KEY_START)
    call reg%add(section, 'sol-format', obj_io%sol_format, 'tecplot ascii', 'Solution (OUTPUT/field.*) format', &
                 'tecplot ascii, tecplot binary, vtk ascii, vtk raw', .false., KEY_FIXED)
    call reg%add(section, 'sol-diter', obj_io%sol_diter, '1000000000', 'Solution output iter frequency', &
                 '> 0', .false., KEY_TAKEN)
    call reg%add(section, 'sol-dtime', obj_io%sol_dtime, '1e30', 'Solution output time frequency', '> 0', .false., KEY_TAKEN)
    call reg%add(section, 'sol-overwrite', obj_io%sol_overwrite, 'true', 'Overwrite solution files', &
                 'true, false', .false., KEY_TAKEN)
    call reg%add(section, 'sol-variables', obj_io%sol_variables, 'thermo', &
                 'Extra solution variables: thermo (adds g, R and the cross-section area A), none', '', .false., KEY_FIXED)
    call reg%add(section, 'res-diter', obj_io%res_diter, '1', 'Residual history iter frequency', '> 0', .false., KEY_TAKEN)
    call reg%add(section, 'shell-diter', obj_io%shell_diter, '1', 'Shell update iter frequency', '> 0', .false., KEY_TAKEN)
    call reg%add(section, 'ini-diter', obj_io%ini_diter, '10000', 'input.ini update iter frequency', '> 0', .false., KEY_TAKEN)
    call reg%add(section, 'ini-error', obj_io%ini_error, 'warn', &
                 'input.ini read again with an error: warn and keep the values held before the reading, or stop '// &
                 '(at set-up every error stops)', 'warn, stop', .false., KEY_TAKEN)

  end subroutine Register_IO_Fields


  subroutine Register_Probes(n, probes_name)
    use ir_precision, only: str
    implicit none
    integer, intent(in)      :: n
    character(*), intent(in) :: probes_name(n)
    integer :: p

    if (.not. allocated(obj_io_probes)) allocate(obj_io_probes(n))
    do p = 1, n
      call reg%add(trim(codename)//'-Probes', 'probe'//trim(str(.true.,p)), obj_io_probes(p)%file, 'probe-placeholder', &
                   'Probe file name', '', .false., KEY_FIXED)
      call reg%add(trim(probes_name(p)), 'variables', obj_io_probes(p)%varnames, 'none', 'Probe variables to write', &
                   '', .false., KEY_FIXED)
      call reg%add(trim(probes_name(p)), 'dtime', obj_io_probes(p)%dtime, '1e30', 'Probe output time frequency', &
                   '> 0', .false., KEY_FIXED)
      call reg%add(trim(probes_name(p)), 'diter', obj_io_probes(p)%diter, '1000000000', 'Probe output iter frequency', &
                   '> 0', .false., KEY_FIXED)
      call reg%add(trim(probes_name(p)), 'index-position', obj_io_probes(p)%iloc, '0 0', &
                   'Probe location by index: block and cell', '>= 0', .false., KEY_FIXED)
      call reg%add(trim(probes_name(p)), 'position', obj_io_probes(p)%loc, '0.0', &
                   'Probe location by abscissa x [m]', '', .false., KEY_FIXED)
    end do

  end subroutine Register_Probes

end module MOSE_Q1D_Read_IO
