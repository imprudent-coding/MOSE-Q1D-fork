!> Initial condition and solution files, in the format of MOSE: cell-centred rho(1..nsc), u, v, w, p and more, on the
!> nodes of each block, in Tecplot or VTK files (ORION). In MOSE-Q1D the fields are those of a row of cells: v = w = 0, and
!> u is the x velocity.
module MOSE_Q1D_IO_Solution
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use IR_Precision, only: I4P, R8P
  use MOSE_Q1D_Parameters_m
  implicit none
  private
  public :: Setup_Input_Solution, Read_Solution, Setup_Output_Solution, Write_Solution

  !> Counters stored with every solution, for a restart: field data of the vtk files, data set auxiliary data of the
  !> Tecplot files
  character(len=25), parameter :: restart_counter_names(4) = [character(len=25) :: &
    'MOSE_Q1D_ITERATION', 'MOSE_Q1D_OUTPUT_NUMBER', 'MOSE_Q1D_LAST_OUTPUT_TIME', 'MOSE_Q1D_RES_REFERENCE']

  !> What Read_Solution found in a restart solution
  type, public :: restart_t
    logical  :: found = .false.      !< The file holds the counters
    logical  :: steady = .false.     !< Written by a steady run (negative solution time)
    integer  :: iteration = 0, output_number = 0
    real(R8) :: time = 0._R8, last_output_time = 0._R8, res_reference = 0._R8
  end type restart_t

  character(len=hlen) :: output_varnames = ''
  integer :: output_nvar = 0
  logical :: write_thermo = .false.

contains

  !> Name of the file the run starts from: INPUT/ic.* (new run) or the last solution of OUTPUT (restart)
  subroutine Setup_Input_Solution ()
    use MOSE_Q1D_Config_Types_m, only: obj_sim_param, obj_io
    use MOSE_Q1D_Global_m,       only: MOSE_Q1D_phase_prefix
    use IR_Precision,         only: str
    implicit none
    logical :: present
    integer :: i
    character(len=llen) :: try
    character(len=:), allocatable :: extension

    if (obj_sim_param%newrun) then
      extension = Extension_Of(obj_io%ini_format)
      obj_io%nameinit = 'INPUT/'//trim(MOSE_Q1D_phase_prefix)//'ic'//extension
    else
      extension = Extension_Of(obj_io%sol_format)
      obj_io%nameinit = 'OUTPUT/'//trim(MOSE_Q1D_phase_prefix)//'field'//extension
      inquire(file=obj_io%nameinit, exist=present)
      if (.not. present) then   ! numbered solutions (sol-overwrite = false): the last one
        i = 0
        do
          i = i + 1
          try = 'OUTPUT/'//trim(MOSE_Q1D_phase_prefix)//'field'//trim(str(.true.,i))//extension
          inquire(file=try, exist=present)
          if (.not. present) exit
          obj_io%nameinit = try
        end do
      end if
    end if

  end subroutine Setup_Input_Solution


  function Extension_Of ( format ) result(extension)
    implicit none
    character(len=*), intent(in)  :: format
    character(len=:), allocatable :: extension

    if (index(format,'vtk') > 0) then
      extension = '.vtm'
    else if (index(format,'ascii') > 0) then
      extension = '.tec'
    else
      extension = '.szplt'
    end if

  end function Extension_Of


  subroutine Read_Solution ( IOfield, restart )
    use MOSE_Q1D_Config_Types_m, only: obj_sim_param, obj_io
    use MOSE_Q1D_Finite_m,       only: Not_Finite
    use MOSE_Q1D_Stop_m,         only: Stop_All
    use Lib_ORION_data
    use Lib_VTK
    use Lib_Tecplot
    implicit none
    type(ORION_data), intent(inout) :: IOfield
    type(restart_t), intent(out)    :: restart
    character(len=llen) :: format, vtspath, name
    character(len=len(restart_counter_names)) :: fldnames(4)
    real(R8P)    :: counters(4), time
    logical      :: found(4), present
    integer(I4P) :: cycle_
    integer      :: error, k

    name = obj_io%nameinit
    inquire(file=name, exist=present)
    if (.not. present) call Stop_All('[ERROR] the solution file '//trim(name)//' does not exist')

    format = obj_io%sol_format
    if (obj_sim_param%newrun) format = obj_io%ini_format
    fldnames = restart_counter_names
    counters = 0._R8P
    found = .false.
    time = 0._R8P

    if (index(format,'vtk') > 0) then
      vtspath = name(1:index(name,'/',back=.true.))   ! the .vtm lists its blocks relative to its own folder
      IOfield%vtk%format = Vtk_Block_Format(name, vtspath)
      error = vtk_read_structured_multiblock(orion=IOfield, vtmpath=name(1:len_trim(name)-4), vtspath=trim(vtspath), &
                                             time=time, cycle=cycle_, fldnames=fldnames, fldvalues=counters,      &
                                             fldfound=found)
      IOfield%solutiontime = time
    else
      IOfield%tec%format = 'binary'
      if (index(format,'ascii') > 0) IOfield%tec%format = 'ascii'
      error = tec_read_structured_multiblock(orion=IOfield, filename=trim(name), cycle=cycle_, fldnames=fldnames, &
                                             fldvalues=counters, fldfound=found)
    end if
    if (error /= 0) call Stop_All('[ERROR] reading the solution file '//trim(name))

    if (obj_sim_param%newrun) return

    ! A Tecplot ASCII file without SOLUTIONTIME gives -huge: a restart goes on from the time of its solution
    time = IOfield%solutiontime
    if (Not_Finite(time) .or. time <= -0.5_R8P*huge(1._R8P)) &
      call Stop_All('[ERROR] restart from '//trim(name)//': the solution holds no valid time. '// &
                    'To start from it, use it as initial condition: INPUT/ic.* with newrun = true')
    do k = 1, size(counters)
      if (found(k) .and. Not_Finite(counters(k))) &
        call Stop_All('[ERROR] '//trim(name)//': '//trim(restart_counter_names(k))//' is not finite')
    end do
    restart%steady = time < 0._R8P
    restart%time   = abs(time)
    restart%found  = all(found)
    if (restart%found) then
      restart%iteration        = nint(counters(1))
      restart%output_number    = nint(counters(2))
      restart%last_output_time = counters(3)
      restart%res_reference    = counters(4)
    end if

  end subroutine Read_Solution


  !> vtk format of the block files of a .vtm (ascii, binary or raw), as the first of them declares it
  function Vtk_Block_Format ( vtmfile, vtspath ) result(format)
    implicit none
    character(len=*), intent(in) :: vtmfile, vtspath
    character(len=6)             :: format
    character(len=llen) :: line, block
    integer :: unit, ios, i1, i2

    format = 'raw'
    block = ''
    open(newunit=unit, file=trim(vtmfile), action='read', status='old', iostat=ios)
    if (ios /= 0) return
    do
      read(unit, '(A)', iostat=ios) line
      if (ios /= 0) exit
      i1 = index(line, 'file="')
      if (i1 == 0) cycle
      i2 = index(line, '.vts"')
      if (i2 > i1+6) block = line(i1+6:i2-1)
      exit
    end do
    close(unit)
    if (len_trim(block) == 0) return

    open(newunit=unit, file=trim(vtspath)//trim(block)//'.vts', action='read', status='old', iostat=ios)
    if (ios /= 0) return
    do
      read(unit, '(A)', iostat=ios) line
      if (ios /= 0) exit
      if (index(line, '<DataArray') == 0) cycle
      if (index(line, 'format="binary"') > 0) format = 'binary'
      if (index(line, 'format="ascii"') > 0)  format = 'ascii'
      exit
    end do
    close(unit)

  end function Vtk_Block_Format


  !> Names of the variables of the solution, and IOfield sized for them on the mesh of the initial condition
  subroutine Setup_Output_Solution ( IOfield )
    use MOSE_Q1D_Config_Types_m, only: obj_io
    use MOSE_Q1D_Global_m,       only: nsc
    use IR_Precision,         only: str
    use Lib_ORION_data
    implicit none
    type(ORION_data), intent(inout) :: IOfield
    integer :: b, i

    output_varnames = ''
    do i = 1, nsc
      output_varnames = trim(output_varnames)//' "rho('//trim(str(.true.,i))//')"'
    end do
    output_varnames = trim(output_varnames)//' "u" "v" "w" "p" "T"'
    output_nvar = nsc + 5
    write_thermo = index(obj_io%sol_variables,'thermo') > 0
    if (write_thermo) then
      output_varnames = trim(output_varnames)//' "g" "R" "A"'
      output_nvar = output_nvar + 3
    end if

    IOfield%vtk%node = .false.
    IOfield%tec%node = .false.
    IOfield%tec%bc   = .false.
    if (index(obj_io%sol_format,'ascii') > 0) then
      IOfield%tec%extension = '.tec'
      IOfield%tec%format = 'ascii'
      IOfield%vtk%format = 'ascii'
    else
      IOfield%tec%extension = '.szplt'
      IOfield%tec%format = 'binary'
      IOfield%vtk%format = 'raw'
    end if

    do b = 1, size(IOfield%block)
      IOfield%block(b)%name = 'Block'//trim(str(.true.,b))
      if (allocated(IOfield%block(b)%vars)) deallocate(IOfield%block(b)%vars)
      allocate(IOfield%block(b)%vars(output_nvar, IOfield%block(b)%Ni, IOfield%block(b)%Nj, IOfield%block(b)%Nk))
    end do

  end subroutine Setup_Output_Solution


  !> Writes OUTPUT/<name> in the solution format
  subroutine Write_Solution ( domain, IOfield, name )
    use MOSE_Q1D_Advanced_Types_m
    use MOSE_Q1D_Config_Types_m, only: obj_io, obj_sim_param, obj_time_scheme
    use MOSE_Q1D_Global_m
    use MOSE_Q1D_Stop_m,         only: Stop_All
    use FLINT_Lib_Thermodynamic
    use Lib_ORION_data
    use Lib_VTK
    use Lib_Tecplot
    implicit none
    type(MOSE_Q1D_domain_type), intent(in) :: domain
    type(ORION_data), intent(inout)     :: IOfield
    character(len=*), intent(in)        :: name     !< Without folder and extension
    character(len=len(output_varnames)) :: vtknames
    real(R8P) :: counters(4)
    real(R8)  :: rho, Rtot, T, p, A
    integer   :: b, i, c, error

    do b = 1, domain%nb
      associate( blk => domain%blk(b), out => IOfield%block(b)%vars )
        do i = 1, blk%ni
          p = blk%P(np,i)
          call co_rotot_Rtot( blk%P(1:nsc,i), rho, Rtot )
          T = p/(rho*Rtot)
          out(1:nsc,i,1,1) = blk%P(1:nsc,i)
          out(nsc+1,i,1,1) = blk%dir * blk%P(nu,i)
          out(nsc+2,i,1,1) = 0._R8P
          out(nsc+3,i,1,1) = 0._R8P
          out(nsc+4,i,1,1) = p
          out(nsc+5,i,1,1) = T
          if (write_thermo) then
            A = 0.5_R8*(blk%A(i-1) + blk%A(i))
            out(nsc+6,i,1,1) = f_gamma( blk%P(1:nsc,i), p, rho, Rtot )
            out(nsc+7,i,1,1) = Rtot
            out(nsc+8,i,1,1) = A
          end if
        end do
      end associate
    end do

    if (obj_time_scheme%time_accurate) then
      IOfield%solutiontime = domain%time
    else
      IOfield%solutiontime = -real(domain%iter,R8P)
    end if
    counters = [real(domain%iter,R8P), real(obj_io%output_number,R8P), &
                real(obj_sim_param%time_from_call,R8P), real(obj_sim_param%res_reference,R8P)]

    if (index(obj_io%sol_format,'vtk') > 0) then
      vtknames = output_varnames
      do c = 1, len_trim(vtknames)
        if (vtknames(c:c) == '"') vtknames(c:c) = ' '
      end do
      call execute_command_line('mkdir -p OUTPUT/vtk')
      error = vtk_write_structured_multiblock(orion=IOfield, vtspath='OUTPUT/vtk/'//trim(name), &
                                              vtmpath='OUTPUT/'//trim(name), varnames=vtknames,  &
                                              time=IOfield%solutiontime, cycle=int(domain%iter,I4P), &
                                              fldnames=restart_counter_names, fldvalues=counters)
    else
      error = tec_write_structured_multiblock(orion=IOfield, varnames=output_varnames, &
                                              filename='OUTPUT/'//trim(name)//trim(IOfield%tec%extension), &
                                              cycle=int(domain%iter,I4P), &
                                              fldnames=restart_counter_names, fldvalues=counters)
    end if
    if (error /= 0) call Stop_All('[ERROR] the solution OUTPUT/'//trim(name)//' cannot be written')

  end subroutine Write_Solution

end module MOSE_Q1D_IO_Solution
