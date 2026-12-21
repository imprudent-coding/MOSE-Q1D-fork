!> Time histories of the solution in chosen cells: OUTPUT/<file>.txt, rows of the iteration (every diter iterations) or
!> of the time (every dtime seconds) followed by the variables, as in MOSE
module MOSE_Q1D_IO_Probes
  use iso_fortran_env, only: I4 => int32, R8 => real64, int64
  use MOSE_Q1D_Parameters_m
  use MOSE_Q1D_Config_Types_m, only: obj_io_probes
  use MOSE_Q1D_Advanced_Types_m
  use MOSE_Q1D_Global_m
  use MOSE_Q1D_Stop_m, only: Stop_All
  implicit none
  private
  public :: Setup_Probes, Write_Probes_Data, Close_Probes, Drop_Rows_After

  type :: obj_probe
    integer :: b = 0, i = 0                                !< Block and cell
    character(len=llen), allocatable :: names(:)
    integer :: ntime = 1                                   !< Next multiple of dtime with a time-based row
    integer :: unit
  end type obj_probe

  type(obj_probe), allocatable :: probe(:)

contains

  subroutine Setup_Probes ( domain, newrun, resume )
    use strings, only: parse
    use IR_Precision, only: str
    implicit none
    type(MOSE_Q1D_domain_type), intent(in) :: domain
    logical, intent(in) :: newrun      !< New run: the files are replaced
    logical, intent(in) :: resume      !< Restart going on: the rows after the restart point are dropped
    character(len=llen) :: tokens(64)
    integer :: p, n, v, ios

    if (.not. allocated(obj_io_probes)) return
    allocate(probe(size(obj_io_probes)))

    do p = 1, size(probe)
      obj_io_probes(p)%file = 'OUTPUT/'//trim(MOSE_Q1D_phase_prefix)//trim(obj_io_probes(p)%file)//'.txt'

      tokens = ''
      call parse(obj_io_probes(p)%varnames, ' ', tokens)
      n = count(tokens /= '')
      probe(p)%names = pack(tokens, tokens /= '')
      do v = 1, n
        if (.not. Known(probe(p)%names(v))) call Stop_All('[ERROR] probe '//trim(str(.true.,p))//': unknown variable "'// &
          trim(probe(p)%names(v))//'" (accepted: rho(n) u v w p T M)')
      end do

      if (all(obj_io_probes(p)%iloc == 0)) then
        call Nearest_Cell ( domain, obj_io_probes(p)%loc, probe(p)%b, probe(p)%i )
      else
        probe(p)%b = obj_io_probes(p)%iloc(1)
        probe(p)%i = obj_io_probes(p)%iloc(2)
        if (probe(p)%b < 1 .or. probe(p)%b > domain%nb) call Stop_All('[ERROR] probe '//trim(str(.true.,p))// &
          ': index-position names no block of the mesh')
        if (probe(p)%i < 1 .or. probe(p)%i > domain%blk(probe(p)%b)%ni) call Stop_All('[ERROR] probe '// &
          trim(str(.true.,p))//': index-position names no cell of the block')
      end if

      probe(p)%ntime = 1
      if (.not. newrun) then
        if (resume) call Drop_Rows_After ( trim(obj_io_probes(p)%file), 1 + n, domain%iter, domain%time )
        if (domain%time / obj_io_probes(p)%dtime < 0.5_R8*huge(1)) &
          probe(p)%ntime = int(domain%time / obj_io_probes(p)%dtime) + 1
        open(newunit=probe(p)%unit, file=trim(obj_io_probes(p)%file), status='unknown', position='append', &
             action='write', iostat=ios)
      else
        open(newunit=probe(p)%unit, file=trim(obj_io_probes(p)%file), status='replace', action='write', iostat=ios)
      end if
      if (ios /= 0) call Stop_All('[ERROR] cannot open the probe file '//trim(obj_io_probes(p)%file))
    end do

  contains

    logical function Known ( name )
      character(len=*), intent(in) :: name
      integer :: s

      Known = any(name == [character(len=1) :: 'u', 'v', 'w', 'p', 'T', 'M'])
      do s = 1, nsc
        if (name == 'rho('//trim(str(.true.,s))//')') Known = .true.
      end do

    end function Known

  end subroutine Setup_Probes


  !> Cell whose centre is the nearest to the abscissa x
  subroutine Nearest_Cell ( domain, x, block_id, cell )
    implicit none
    type(MOSE_Q1D_domain_type), intent(in) :: domain
    real(R8), intent(in) :: x
    integer, intent(out) :: block_id, cell
    real(R8) :: d, dmin
    integer  :: b, i

    dmin = huge(1._R8)
    block_id = 1
    cell = 1
    do b = 1, domain%nb
      do i = 1, domain%blk(b)%ni
        d = abs( x - 0.5_R8*(domain%blk(b)%x(i-1) + domain%blk(b)%x(i)) )
        if (d < dmin) then
          dmin = d
          block_id = b
          cell = i
        end if
      end do
    end do

  end subroutine Nearest_Cell


  subroutine Write_Probes_Data ( domain )
    use FLINT_Lib_Thermodynamic, only: co_rotot_Rtot, f_ss
    use IR_Precision, only: str
    implicit none
    type(MOSE_Q1D_domain_type), intent(in) :: domain
    real(R8), allocatable :: values(:)
    real(R8) :: rho, Rtot, T, M
    integer  :: p, v, s
    logical  :: by_iter, by_time

    if (.not. allocated(probe)) return

    do p = 1, size(probe)
      by_iter = mod(domain%iter, obj_io_probes(p)%diter) == 0
      by_time = domain%time >= obj_io_probes(p)%dtime * probe(p)%ntime
      if (.not. (by_iter .or. by_time)) cycle

      associate( blk => domain%blk(probe(p)%b), P_ => domain%blk(probe(p)%b)%P(:,probe(p)%i) )
        call co_rotot_Rtot( P_(1:nsc), rho, Rtot )
        T = P_(np)/(rho*Rtot)
        M = abs(P_(nu))/f_ss( P_(1:nsc), P_(np), rho, Rtot )
        allocate(values(size(probe(p)%names)))
        values = 0._R8
        do v = 1, size(values)
          select case (trim(probe(p)%names(v)))
          case ('u'); values(v) = blk%dir * P_(nu)
          case ('v', 'w')
          case ('p'); values(v) = P_(np)
          case ('T'); values(v) = T
          case ('M'); values(v) = M
          case default
            do s = 1, nsc
              if (probe(p)%names(v) == 'rho('//trim(str(.true.,s))//')') values(v) = P_(s)
            end do
          end select
        end do
      end associate

      if (by_iter) then
        write(probe(p)%unit,*) domain%iter, values
      else
        write(probe(p)%unit,*) domain%time, values
      end if
      flush(probe(p)%unit)
      if (by_time) then
        do while (domain%time >= obj_io_probes(p)%dtime * probe(p)%ntime)
          probe(p)%ntime = probe(p)%ntime + 1
        end do
      end if
      deallocate(values)
    end do

  end subroutine Write_Probes_Data


  subroutine Close_Probes ()
    implicit none
    integer :: p

    if (.not. allocated(probe)) return
    do p = 1, size(probe)
      close(probe(p)%unit)
    end do
    deallocate(probe)

  end subroutine Close_Probes


  !> Removes from a history file the rows written after the point a restart goes on from. A row begins with an iteration
  !> (an integer) or a time (a real), holds ncol values and may be wrapped over several lines.
  subroutine Drop_Rows_After ( file, ncol, iteration, time )
    implicit none
    character(len=*), intent(in) :: file
    integer,          intent(in) :: ncol, iteration
    real(R8),         intent(in) :: time
    character(len=32768) :: line
    integer  :: unit, ios, nkeep, nrow, nval, k, k1, k2, it
    real(R8) :: t
    logical  :: later

    open(newunit=unit, file=file, status='old', action='readwrite', iostat=ios)
    if (ios /= 0) return
    nkeep = 0   ! lines to keep
    nrow  = 0   ! lines up to the last row that is kept whole
    nval  = 0   ! values counted in the lines kept
    do
      read(unit,'(A)',iostat=ios) line
      if (ios /= 0) exit
      if (mod(nval, ncol) == 0 .and. len_trim(line) > 0) then
        k1 = verify(line, ' ')
        k2 = k1 + index(line(k1:), ' ') - 2
        later = .false.
        if (scan(line(k1:k2), '.eEdD') > 0) then
          read(line(k1:k2),*,iostat=ios) t
          if (ios == 0) later = t > time + abs(time) * 1.0e-12_R8
        else
          read(line(k1:k2),*,iostat=ios) it
          if (ios == 0) later = it > iteration
        end if
        if (later) exit
        nrow = nkeep
      end if
      do k = 1, len_trim(line)
        if (line(k:k) /= ' ') then
          if (k == 1) then
            nval = nval + 1
          else if (line(k-1:k-1) == ' ') then
            nval = nval + 1
          end if
        end if
      end do
      nkeep = nkeep + 1
    end do
    if (mod(nval, ncol) /= 0) nkeep = nrow   ! the run stopped in the middle of a row
    rewind(unit)
    do k = 1, nkeep
      read(unit,'(A)',iostat=ios) line
      if (ios /= 0) exit
    end do
    endfile(unit)
    close(unit)

  end subroutine Drop_Rows_After

end module MOSE_Q1D_IO_Probes
