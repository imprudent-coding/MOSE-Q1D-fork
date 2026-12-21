module MOSE_Q1D_Read_Ini
  implicit none
  private
  public :: Read_Inifile, Read_Inifile_Runtime

contains

  !> Reads input.ini at the set-up
  subroutine Read_Inifile()
    use Finer,                 only: file_ini
    use MOSE_Q1D_Global_m,        only: nsc
    use MOSE_Q1D_Read_Sim_Param,  only: Register_Sim_Param
    use MOSE_Q1D_Read_IO,         only: Register_IO_Fields, Register_Probes
    use MOSE_Q1D_Read_Numerics,   only: Register_Numerics
    use MOSE_Q1D_Read_Physics,    only: Register_Physics
    use MOSE_Q1D_Backend_INI,     only: Load_Ini, Scan_Ini
    use MOSE_Q1D_Input_Registry,  only: Save_Start_Values
    use MOSE_Q1D_Config_Types_m,  only: obj_chemistry
    implicit none
    type(file_ini) :: fini
    integer :: nprobes
    character(len=16), allocatable :: probes_name(:)
    logical :: taken

    allocate(obj_chemistry%RT(1:nsc+1), obj_chemistry%AT(1:nsc+1))

    call Load_Input_File(fini, .false., taken)
    call Scan_Ini(fini, nprobes, probes_name)
    call Register_Sim_Param()
    call Register_IO_Fields()
    call Register_Probes(nprobes, probes_name)
    call Register_Numerics()
    call Register_Physics()
    call Load_Ini(fini)
    call Save_Start_Values()
    call Warn_Unread_Keys()

  end subroutine Read_Inifile


  !> Warns about the keys of input.ini that no parameter of the registry reads (typos, sections of other codes)
  subroutine Warn_Unread_Keys()
    use MOSE_Q1D_Input_Registry, only: reg
    implicit none
    character(len=1024) :: line, section, key
    integer :: unit, ios, n, eq, i
    logical :: known

    open(newunit=unit, file='input.ini', status='old', action='read', iostat=ios)
    if (ios /= 0) return
    section = ''
    n = 0
    do
      read(unit, '(A)', iostat=ios) line
      if (ios /= 0) exit
      n = n + 1
      line = adjustl(line)
      if (len_trim(line) == 0) cycle
      if (scan(line(1:1), '!;#') == 1) cycle
      if (line(1:1) == '[') then
        if (index(line, ']') > 2) section = adjustl(line(2:index(line, ']')-1))
        cycle
      end if
      eq = index(line, '=')
      if (eq <= 1) cycle
      key = adjustl(line(1:eq-1))
      known = .false.
      do i = 1, reg%size
        if (reg%params(i)%section == trim(section) .and. reg%params(i)%name == trim(key)) then
          known = .true.
          exit
        end if
      end do
      if (.not. known) write(*,'(A,I0,A)') '[WARNING] input.ini, line ', n, &
        ': '//trim(key)//' of ['//trim(section)//'] is not a parameter of MOSE-Q1D: ignored'
    end do
    close(unit)

  end subroutine Warn_Unread_Keys


  !> Reads input.ini again during the run
  subroutine Read_Inifile_Runtime(iter)
    use Finer,                only: file_ini
    use MOSE_Q1D_Backend_INI,    only: Load_Ini, Lists_Changed
    use MOSE_Q1D_Input_Registry, only: Validate_Registry, Save_Values, Restore_Values, Fixed_Key_Changed, Keep_Fixed_Values
    use MOSE_Q1D_Config_Types_m, only: obj_io
    use MOSE_Q1D_Stop_m,         only: Stop_All
    implicit none
    integer, intent(in) :: iter   !< The iteration at which input.ini is read again
    type(file_ini) :: fini
    character(len=1024) :: out
    logical :: warn, taken

    warn = ( trim(obj_io%ini_error) == 'warn' )
    call Load_Input_File(fini, warn, taken)
    if (.not. taken) return
    call Save_Values()
    call Load_Ini(fini)
    out = Validate_Registry()
    if (index(out,'ERROR') == 0) out = Fixed_Key_Changed()
    if (index(out,'ERROR') == 0) out = Lists_Changed(fini)
    if (index(out,'ERROR') > 0) then
      if (.not. warn) call Stop_All(trim(out))
      write(*,'(A,I0,A)') '[WARNING] input.ini read again at iteration ', iter, ' is not taken: '//trim(out)
      call Restore_Values()
      return
    end if
    call Keep_Fixed_Values()

  end subroutine Read_Inifile_Runtime


  subroutine Load_Input_File(fini, not_fatal, taken)
    use Finer,        only: file_ini
    use MOSE_Q1D_Stop_m, only: Stop_All
    implicit none
    type(file_ini), intent(inout) :: fini
    logical, intent(in)           :: not_fatal  !< A reading during the run with ini-error = warn
    logical, intent(out)          :: taken
    integer :: error
    logical :: present

    taken = .false.
    inquire(file='input.ini', exist=present)
    if (present) then
      call fini%load(filename='input.ini', error=error)
      taken = ( error == 0 )
    end if
    if (.not. taken) then
      if (.not. not_fatal) call Stop_All('[ERROR] input.ini is missing or cannot be read by the INI reader')
      write(*,'(A)') '[WARNING] input.ini cannot be read again: the run goes on with the values it had'
    end if

  end subroutine Load_Input_File

end module MOSE_Q1D_Read_Ini
