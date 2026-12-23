!> INPUT/bc.txt, in the format of MOSE: for every boundary face of a cell, a line "block i j k face type" and, for the
!> types that have data, a property line. In quasi-1D the faces 1 (i = 1) and 2 (i = ni) are the two ends of a block;
!> the faces 3 to 6 are the lateral ones, which hold no information here.
module MOSE_Q1D_IO_BC
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use MOSE_Q1D_Advanced_Types_m
  use MOSE_Q1D_Global_m
  use MOSE_Q1D_Parameters_m
  use MOSE_Q1D_Finite_m, only: Not_Finite
  use MOSE_Q1D_Stop_m,   only: Stop_All
  implicit none
  private
  public :: Setup_BC, Print_BC_Summary

  real(R8), parameter :: EMPTY = -huge(1._R8)   !< A number of a property line not given
  integer,  parameter :: IEMPTY = -huge(1)

  integer :: unit_bc, nline
  character(len=64) :: bc_name

contains

  subroutine Setup_BC ( domain )
    implicit none
    type(MOSE_Q1D_domain_type), intent(inout) :: domain

    call Read_BCfile ( domain )
    call Check_Records ( domain )

  end subroutine Setup_BC


  subroutine Read_BCfile ( domain )
    implicit none
    type(MOSE_Q1D_domain_type), intent(inout) :: domain
    character(len=hlen) :: line
    integer :: ios, b, i, j, k, f, code, expected
    logical :: present

    bc_name = 'INPUT/'//trim(MOSE_Q1D_phase_prefix)//'bc.txt'
    open(newunit=unit_bc, file=trim(bc_name), status='old', action='read', iostat=ios)
    if (ios /= 0) call Stop_All('[ERROR] '//trim(bc_name)//' is missing or cannot be read')
    nline = 0

    do
      call Next_Line(line, present)
      if (.not. present) exit
      read(line, *, iostat=ios) b, i, j, k, f, code
      if (ios /= 0) call Error('a record "block i j k face type" is expected')
      if (b < 1 .or. b > domain%nb) call Error('there is no block with this number')
      if (f < 1 .or. f > 6) call Error('the face must be 1 to 6')

      if (f > 2) then   ! a lateral face: no flux through it in quasi-1D
        select case (code)
        case (0, 200, 300, 400)
        case (101, 201)
          call Property_Line(line)
        case default
          call Error('a lateral face (3 to 6) of a quasi-1D block takes a type 0, 101, 200, 201, 300 or 400 only')
        end select
        cycle
      end if

      expected = 1
      if (f == 2) expected = domain%blk(b)%ni
      if (i /= expected .or. j /= 1 .or. k /= 1) &
        call Error('the cell of face 1 is i = 1, that of face 2 is i = ni, with j = k = 1')
      if (domain%blk(b)%bc(f)%type /= 0) call Error('this face has a record already')
      call Read_Record ( domain, domain%blk(b)%bc(f), b, f, code )
    end do
    close(unit_bc)

  end subroutine Read_BCfile


  !> Next line that is not blank. A line that does not fit is an error: it would lose its last values
  subroutine Next_Line ( line, present )
    use ir_precision, only: str
    implicit none
    character(len=*), intent(out) :: line
    logical, intent(out) :: present
    integer :: ios, length

    present = .false.
    do
      read(unit_bc, '(A)', advance='no', size=length, iostat=ios) line
      if (ios /= 0 .and. .not. is_iostat_eor(ios) .and. length == 0) return
      nline = nline + 1
      if (ios == 0) call Error('the line is longer than '//trim(str(.true.,len(line)))//' characters')   ! no end of record met
      if (len_trim(line) > 0) exit
    end do
    present = .true.

  end subroutine Next_Line


  subroutine Property_Line ( line )
    implicit none
    character(len=*), intent(out) :: line
    logical :: present

    call Next_Line(line, present)
    if (.not. present) call Error('the property line is missing')

  end subroutine Property_Line


  subroutine Error ( message )
    use ir_precision, only: str
    implicit none
    character(len=*), intent(in) :: message

    call Stop_All('[ERROR] '//trim(bc_name)//', line '//trim(str(.true.,nline))//': '//message)

  end subroutine Error


  !> Property line of one end of a block
  subroutine Read_Record ( domain, bc, b, f, code )
    use MOSE_Q1D_Lib_BC_Fluxes_Inflow_Nozzle, only: Nozzle_Design_State
    implicit none
    type(MOSE_Q1D_domain_type), intent(in) :: domain
    type(MOSE_Q1D_bc_type), intent(inout)  :: bc
    integer, intent(in) :: b, f, code
    character(len=hlen) :: line, filename
    character(len=32)   :: alpha, beta
    real(R8) :: massf(nsc), Gstar
    integer  :: ios, is, js, ks, d(4), status, comma

    bc%type = code
    massf = EMPTY
    alpha = ' '
    beta  = ' '

    select case (code)

    case (300, 400)   ! wall, extrapolation: no data

    case (101, 201)
      call Property_Line(line)
      read(line, *, iostat=ios) bc%bs, is, js, ks, bc%fs, d
      if (ios /= 0) call Error('connection: "bs is js ks fs d11 d12 d21 d22" is expected')
      if (bc%bs < 1 .or. bc%bs > domain%nb) call Error('connection: there is no donor block with this number')
      if (bc%fs /= 1 .and. bc%fs /= 2) call Error('connection: the donor face must be 1 or 2')
      if (is /= merge(1, domain%blk(bc%bs)%ni, bc%fs == 1) .or. js /= 1 .or. ks /= 1) &
        call Error('connection: the donor cell is not the one of the donor face')

    case (401, 402)
      call Property_Line(line)
      bc%T = EMPTY; bc%p = EMPTY; bc%rel = EMPTY
      if (code == 401) then
        read(line, *, iostat=ios) bc%T, bc%p, alpha, beta, bc%rel, massf
        if (ios /= 0) call Error('401: "T0 p0 alpha beta rel massf" is expected')
        call Need([bc%T, bc%p], 'T0 p0', positive=.true.)
      else
        filename = ' '
        read(line, *, iostat=ios) bc%T, filename, alpha, beta, bc%rel, massf
        if (ios /= 0 .or. len_trim(filename) == 0) call Error('402: "T0 p0_file alpha beta rel massf" is expected '// &
          '(quote a file name that holds / or blanks)')
        call Need([bc%T], 'T0', positive=.true.)
        call bc%series%initialize(trim(filename))
      end if
      call Need_Direction(alpha, beta)

    case (403, 404)
      call Property_Line(line)
      bc%T = EMPTY; bc%g = EMPTY; bc%rel = EMPTY
      read(line, *, iostat=ios) bc%T, bc%g, alpha, beta, bc%rel, massf
      if (ios /= 0) call Error('403, 404: "T g alpha beta rel massf" is expected')
      call Need([bc%T], 'T', positive=.true.)
      call Need([bc%g], 'g (positive into the domain)', positive=.false.)
      call Need_Direction(alpha, beta)

    case (405)
      call Property_Line(line)
      bc%mach = EMPTY; bc%T = EMPTY; bc%p = EMPTY; bc%rel = EMPTY
      read(line, *, iostat=ios) bc%mach, bc%T, bc%p, alpha, beta, bc%rel, massf
      if (ios /= 0) call Error('405: "mach T p alpha beta rel massf" is expected')
      call Need([bc%mach, bc%T, bc%p], 'mach T p', positive=.true.)
      call Need_Direction(alpha, beta)

    case (406)
      call Property_Line(line)
      bc%p = EMPTY; bc%rel = EMPTY
      read(line, *, iostat=ios) bc%p, bc%rel
      if (ios /= 0) call Error('406: "p_back rel" is expected')
      call Need([bc%p], 'p_back', positive=.true.)

    case (407)
      call Property_Line(line)
      bc%T = EMPTY; bc%p = EMPTY; bc%p_back = EMPTY; bc%rel = EMPTY
      read(line, *, iostat=ios) bc%T, bc%p, bc%p_back, alpha, beta, bc%rel, massf
      if (ios /= 0) call Error('407: "T0 p0 p_back alpha beta rel massf" is expected')
      call Need([bc%T, bc%p, bc%p_back], 'T0 p0 p_back', positive=.true.)
      call Need_Direction(alpha, beta)

    case (408)
      call Property_Line(line)
      bc%T = EMPTY; bc%un = EMPTY; bc%rel = EMPTY
      read(line, *, iostat=ios) bc%T, bc%un, alpha, beta, bc%rel, massf
      if (ios /= 0) call Error('408: "T un alpha beta rel massf" is expected')
      call Need([bc%T], 'T', positive=.true.)
      call Need([bc%un], 'un (positive into the domain)', positive=.false.)
      call Need_Direction(alpha, beta)

    case (410)
      call Property_Line(line)
      line = adjustl(line)
      comma = index(line, ',')
      if (comma > 0) then
        bc%periodic = index(line(comma:), 'periodic') > 0
        line = line(1:comma-1)
      end if
      call Read_Profile ( trim(line), domain%blk(b), b, f, bc )

    case (420)
      call Property_Line(line)
      bc%T = EMPTY; bc%p = EMPTY; bc%p_sub = EMPTY; bc%p_sup = EMPTY; bc%g = EMPTY; bc%rel = EMPTY
      read(line, *, iostat=ios) bc%T, bc%p, bc%p_sub, bc%p_sup, bc%g, bc%rel, massf
      if (ios /= 0) call Error('420: "T0 p0 p_sub p_sup g rel massf" is expected')
      call Need([bc%T, bc%p, bc%p_sub, bc%p_sup], 'T0 p0 p_sub p_sup', positive=.true.)
      call Need([bc%g], 'g (positive into the domain)', positive=.false.)
      if (.not. (bc%p_sup <= bc%p_sub .and. bc%p_sub < bc%p)) &
        call Error('420: the thresholds must satisfy 0 < p_sup <= p_sub < p0')

    case (501)
      call Property_Line(line)
      bc%gid = IEMPTY; bc%role = IEMPTY
      bc%K = EMPTY; bc%rel = EMPTY; bc%mdot_ratio = EMPTY; bc%p0_ratio = EMPTY; bc%dh0 = EMPTY
      read(line, *, iostat=ios) bc%gid, bc%role, bc%K, bc%rel, bc%mdot_ratio, bc%p0_ratio, bc%dh0
      if (ios /= 0 .or. bc%gid == IEMPTY .or. bc%role == IEMPTY) &
        call Error('501: "gid role K rel mdot_ratio p0_ratio dh0" is expected')
      call Need([bc%K], 'K', positive=.false.)
      call Need([bc%mdot_ratio, bc%p0_ratio], 'mdot_ratio p0_ratio', positive=.true.)
      if (bc%role /= 1 .and. bc%role /= 2) call Error('501: role is 1 (outlet) or 2 (inlet)')
      if (bc%gid < 1) call Error('501: gid must be at least 1')
      if (bc%rel == 0._R8) call Error('501: rel must be in (0, 1]')
      if (bc%dh0 == EMPTY .or. Not_Finite(bc%dh0)) call Error('501: dh0 is missing or not finite')

    case default
      call Error('boundary condition type not available in MOSE-Q1D')

    end select

    if (code >= 401 .and. code /= 410) then
      if (bc%rel == EMPTY .or. Not_Finite(bc%rel)) call Error('rel is missing or not finite')
      if (bc%rel < 0._R8 .or. bc%rel > 1._R8) call Error('rel must be between 0 and 1')
    end if

    select case (code)
    case (401:405, 407, 408, 420)
      call Need(massf, 'massf', positive=.false.)
      if (abs(sum(massf) - 1._R8) > 1.e-6_R8) &
        write(*,'(A,I0,A,ES12.4)') '[WARNING] bc.txt, line ', nline, ': the mass fractions sum to ', sum(massf)
      bc%massf = massf
    end select

    if (code == 420) then
      call Nozzle_Design_State ( bc%T, bc%p, bc%g, bc%massf, Gstar, bc%p_design, bc%rho_design, bc%p_shock, status )
      select case (status)
      case (0, 1)
      case (2, 4)
        call Error('420: a state of the nozzle is below the lowest temperature of the thermodynamic tables')
      case (3)
        call Error('420: g is above the choked mass flux of T0, p0 and the gas: no nozzle exit has that mass flux')
      case (6)
        call Error('420: T0 is above the temperatures of the thermodynamic tables')
      case default
        call Error('420: the states of the nozzle did not converge')
      end select
    end if

  end subroutine Read_Record


  !> The numbers of a property line are given, finite, and positive (or, when not positive, not negative)
  subroutine Need ( values, names, positive )
    implicit none
    real(R8), intent(in)         :: values(:)
    character(len=*), intent(in) :: names
    logical, intent(in)          :: positive
    integer :: i

    do i = 1, size(values)
      if (Not_Finite(values(i))) call Error(names//': a value is not finite (NaN or infinity)')
      if (values(i) == EMPTY) call Error(names//': a value is missing')
      if (positive) then
        if (values(i) <= 0._R8) call Error(names//': the values must be positive')
      else
        if (values(i) < 0._R8) call Error(names//': the values must not be negative')
      end if
    end do

  end subroutine Need


  !> The gas of an inlet of a quasi-1D duct enters along x: each angle is the word normal or has a zero tangent
  subroutine Need_Direction ( alpha, beta )
    implicit none
    character(len=*), intent(in) :: alpha, beta

    call Check(alpha)
    call Check(beta)

  contains

    subroutine Check(token)
      character(len=*), intent(in) :: token
      real(R8) :: angle
      integer  :: ios

      if (trim(token) == 'normal') return
      read(token, *, iostat=ios) angle
      if (ios /= 0 .or. len_trim(token) == 0) call Error('the flow angles alpha and beta are numbers [rad] or "normal"')
      if (Not_Finite(angle)) call Error('a flow angle is not finite')
      if (abs(sin(angle)) > 1.e-6_R8) &
        call Error('a quasi-1D inlet has no transverse velocity: alpha and beta must be "normal" (or 0)')

    end subroutine Check

  end subroutine Need_Direction


  !> File of a 410 face, in the form of MOSE: Tecplot ASCII, one zone per block and instant, with SOLUTIONTIME and the
  !> block in the title T="B<block>_..." (no title: block 1 when other zones name one). Of the zones of the block at an
  !> instant, the one nearest to the face in x is taken. Variables by name: rho(n) (0 if absent), u, p; v and w are not
  !> used. The state of a zone is the mean of its values.
  subroutine Read_Profile ( file, blk, b, f, bc )
    use strings, only: lowercase
    implicit none
    character(len=*), intent(in)       :: file
    type(MOSE_Q1D_block_type), intent(in) :: blk
    integer, intent(in)                :: b, f
    type(MOSE_Q1D_bc_type), intent(inout) :: bc
    character(len=32768) :: line
    character(len=:), allocatable :: variables, header
    character(len=32), allocatable :: names(:)
    real(R8), allocatable :: values(:), times(:), states(:,:), dist(:)
    integer,  allocatable :: block_of(:)
    real(R8) :: state(nprim), time, x_face, x_zone
    integer  :: unit, ios, nvar, ncoord, i, ix, zone_block, n
    integer, allocatable :: column(:)
    logical  :: more, in_data

    open(newunit=unit, file=file, status='old', action='read', iostat=ios)
    if (ios /= 0) call Stop_All('[ERROR] profile file '//file//' (type 410) cannot be opened')

    ! VARIABLES list, up to the first zone
    variables = ''
    do
      read(unit, '(A)', iostat=ios) line
      if (ios /= 0) call Stop_All('[ERROR] profile file '//file//': no ZONE')
      line = adjustl(line)
      if (index(lowercase(line), 'zone') == 1) exit
      if (index(lowercase(line), 'title') == 1 .or. line(1:1) == '#') cycle
      variables = variables//' '//trim(line)
    end do
    call Parse_Names ( variables, names )
    nvar = size(names)
    ncoord = count(names == 'x' .or. names == 'y' .or. names == 'z')

    allocate(column(nprim))
    column = 0
    ix = 0
    do i = 1, nvar
      if (names(i) == 'x') ix = i
      if (names(i) == 'u') column(nu) = i
      if (names(i) == 'p') column(np) = i
      if (i_species(names(i)) > 0) column(i_species(names(i))) = i
    end do
    if (column(nu) == 0 .or. column(np) == 0 .or. all(column(1:nsc) == 0)) &
      call Stop_All('[ERROR] profile file '//file//': the variables u, p and at least one rho(n) are needed')

    x_face = blk%x(merge(0, blk%ni, f == 1))
    allocate(times(0), states(nprim,0), dist(0), block_of(0))
    more = .true.
    do while (more)
      ! line holds the ZONE record; the header goes on until the first line of numbers
      header = trim(line)
      allocate(values(0))
      in_data = .false.
      do
        read(unit, '(A)', iostat=ios) line
        if (ios /= 0) then
          more = .false.
          exit
        end if
        line = adjustl(line)
        if (len_trim(line) == 0 .or. line(1:1) == '#') cycle
        if (index(lowercase(line), 'zone') == 1) exit
        if (scan(line(1:1), '0123456789+-.') == 1) then
          in_data = .true.
          call Append_Numbers ( line, values )
        else if (.not. in_data) then
          header = header//' '//trim(line)
        end if
      end do
      call Zone_State ( lowercase(header), values, state, time, x_zone, zone_block )
      times = [times, time]
      states = reshape([states, state], [nprim, size(times)])
      block_of = [block_of, zone_block]
      dist = [dist, abs(x_zone - x_face)]
      deallocate(values)
    end do
    close(unit)

    ! The zones of this block, one per instant
    if (any(block_of > 0)) where (block_of == 0) block_of = 1
    allocate(bc%tab_time(0), bc%tab_prim(nprim,0))
    n = 0
    do i = 1, size(times)
      if (block_of(i) /= 0 .and. block_of(i) /= b) cycle
      if (n > 0) then
        if (times(i) < bc%tab_time(n)) call Stop_All('[ERROR] profile file '//file//': the times decrease')
        if (times(i) == bc%tab_time(n)) then   ! another zone of the same instant: that of the other face
          if (dist(i) < x_zone) then
            bc%tab_prim(:,n) = states(:,i)
            x_zone = dist(i)
          end if
          cycle
        end if
      end if
      n = n + 1
      x_zone = dist(i)   ! from here on, the distance of the zone kept for this instant
      bc%tab_time = [bc%tab_time, times(i)]
      bc%tab_prim = reshape([bc%tab_prim, states(:,i)], [nprim, n])
    end do
    if (n == 0) call Stop_All('[ERROR] profile file '//file//': no zone for the block of the face')
    bc%tab_prim(nu,:) = blk%dir * bc%tab_prim(nu,:)

  contains

    integer function i_species ( name )
      use ir_precision, only: str
      character(len=*), intent(in) :: name
      integer :: s

      i_species = 0
      do s = 1, nsc
        if (trim(name) == 'rho('//trim(str(.true.,s))//')' .or. trim(name) == 'rho'//trim(str(.true.,s))) i_species = s
      end do
      if (nsc == 1 .and. trim(name) == 'rho') i_species = 1

    end function i_species

    !> State, time, abscissa and block of a zone from its header and numbers
    subroutine Zone_State ( header, values, state, time, x_zone, zone_block )
      character(len=*), intent(in) :: header
      real(R8), intent(in)  :: values(:)
      real(R8), intent(out) :: state(nprim), time, x_zone
      integer, intent(out)  :: zone_block
      integer  :: ni_, nj_, nk_, nn, nc, c, v, first, last, p, ios_
      real(R8) :: mean(nvar)
      logical  :: found

      ni_ = nint(Header_Value(header, 'i', 1._R8, found))
      nj_ = nint(Header_Value(header, 'j', 1._R8, found))
      nk_ = nint(Header_Value(header, 'k', 1._R8, found))
      time = Header_Value(header, 'solutiontime', 0._R8, found)
      if (Not_Finite(time)) call Stop_All('[ERROR] profile file '//file//': SOLUTIONTIME is not finite')
      nn = ni_*nj_*nk_
      nc = max(ni_-1,1)*max(nj_-1,1)*max(nk_-1,1)

      zone_block = 0
      p = index(header, '"b')
      if (p > 0) then
        c = verify(header(p+2:), '0123456789') - 1
        if (c > 0) read(header(p+2:p+1+c), *, iostat=ios_) zone_block
      end if

      if (size(values) == nvar*nn) then
        if (index(header, 'block') > 0 .and. index(header, 'datapacking=point') == 0) then
          do v = 1, nvar
            mean(v) = sum(values((v-1)*nn+1 : v*nn))/nn
          end do
        else
          do v = 1, nvar
            mean(v) = sum(values(v::nvar))/nn
          end do
        end if
      else if (size(values) == ncoord*nn + (nvar-ncoord)*nc) then   ! coordinates at nodes, the rest at cells
        first = 1
        do v = 1, nvar
          c = merge(nn, nc, v <= ncoord)
          last = first + c - 1
          mean(v) = sum(values(first:last))/c
          first = last + 1
        end do
      else
        call Stop_All('[ERROR] profile file '//file//': a zone does not hold the values its header announces')
      end if

      x_zone = x_face
      if (ix > 0) x_zone = mean(ix)
      do v = 1, nprim
        state(v) = 0._R8   ! a species that the file does not name has zero density
        if (column(v) > 0) state(v) = mean(column(v))
      end do
      if (any(Not_Finite(state))) call Stop_All('[ERROR] profile file '//file//': a value is not finite')
      if (any(state(1:nsc) < 0._R8) .or. sum(state(1:nsc)) <= 0._R8 .or. state(np) <= 0._R8) &
        call Stop_All('[ERROR] profile file '//file//': the densities and the pressure must be positive')

    end subroutine Zone_State

  end subroutine Read_Profile


  !> Value of "key=value" in a lowercase zone header
  function Header_Value ( header, key, default, found ) result(value)
    implicit none
    character(len=*), intent(in) :: header, key
    real(R8), intent(in) :: default
    logical, intent(out) :: found
    real(R8) :: value
    integer  :: p, q, ios

    value = default
    found = .false.
    p = 1
    do
      q = index(header(p:), key)
      if (q == 0) return
      q = p + q - 1
      p = q + len(key)
      if (q > 1) then
        if (scan(header(q-1:q-1), ' ,') == 0) cycle
      end if
      q = p
      do while (q <= len(header))
        if (header(q:q) /= ' ') exit
        q = q + 1
      end do
      if (q > len(header)) return
      if (header(q:q) /= '=') cycle
      read(header(q+1:), *, iostat=ios) value
      found = ios == 0
      return
    end do

  end function Header_Value


  !> Names of a Tecplot "VARIABLES = ..." list, lowercase, quoted or not
  subroutine Parse_Names ( list, names )
    use strings, only: lowercase
    implicit none
    character(len=*), intent(in) :: list
    character(len=32), allocatable, intent(out) :: names(:)
    integer :: p, q, n

    allocate(names(0))
    n = len(list)
    p = index(list, '=') + 1
    do while (p <= n)
      if (scan(list(p:p), ' ,') == 1) then
        p = p + 1
        cycle
      end if
      if (list(p:p) == '"') then
        q = index(list(p+1:), '"')
        if (q == 0) exit
        names = [character(len=32) :: names, lowercase(list(p+1:p+q-1))]
        p = p + q + 1
      else
        q = scan(list(p:), ' ,')
        if (q == 0) q = n - p + 2
        names = [character(len=32) :: names, lowercase(list(p:p+q-2))]
        p = p + q - 1
      end if
    end do

  end subroutine Parse_Names


  subroutine Append_Numbers ( line, values )
    implicit none
    character(len=*), intent(in) :: line
    real(R8), allocatable, intent(inout) :: values(:)
    real(R8) :: v
    integer  :: p, q, n, ios

    n = len_trim(line)
    p = 1
    do while (p <= n)
      if (scan(line(p:p), ' ,'//achar(9)) == 1) then
        p = p + 1
        cycle
      end if
      q = scan(line(p:n), ' ,'//achar(9))
      if (q == 0) q = n - p + 2
      read(line(p:p+q-2), *, iostat=ios) v
      if (ios /= 0) call Stop_All('[ERROR] profile file of a type 410: "'//line(p:p+q-2)//'" is not a number')
      values = [values, v]
      p = p + q - 1
    end do

  end subroutine Append_Numbers


  !> Every end of every block has a record, and the two records of a connection point at each other
  subroutine Check_Records ( domain )
    use ir_precision, only: str
    implicit none
    type(MOSE_Q1D_domain_type), intent(in) :: domain
    integer :: b, f

    do b = 1, domain%nb
      do f = 1, 2
        associate( bc => domain%blk(b)%bc(f) )
          if (bc%type == 0) call Stop_All('[ERROR] '//trim(bc_name)//': no record for face '//trim(str(.true.,f))// &
            ' of block '//trim(str(.true.,b)))
          if (bc%type == 101 .or. bc%type == 201) then
            associate( donor => domain%blk(bc%bs)%bc(bc%fs) )
              if ((donor%type /= 101 .and. donor%type /= 201) .or. donor%bs /= b .or. donor%fs /= f) &
                call Stop_All('[ERROR] '//trim(bc_name)//': the connection of face '//trim(str(.true.,f))// &
                  ' of block '//trim(str(.true.,b))//' is not given back by the record of its donor')
            end associate
          end if
        end associate
      end do
    end do

  end subroutine Check_Records


  subroutine Print_BC_Summary ( domain )
    implicit none
    type(MOSE_Q1D_domain_type), intent(in) :: domain
    integer :: b, f

    write(*,'(A)') ' Boundary conditions:'
    do b = 1, domain%nb
      do f = 1, 2
        write(*,'(A,I0,A,I0,A,A)') ' -  block ', b, ', face ', f, ' --> ', trim(Type_Name(domain%blk(b)%bc(f)))
      end do
    end do

  contains

    function Type_Name ( bc ) result(name)
      type(MOSE_Q1D_bc_type), intent(in) :: bc
      character(len=64) :: name

      select case (bc%type)
      case (101);  write(name,'(A,I0,A,I0)') 'connection with block ', bc%bs, ', face ', bc%fs
      case (201);  write(name,'(A,I0,A,I0)') 'periodic with block ', bc%bs, ', face ', bc%fs
      case (300);  name = 'wall'
      case (400);  name = 'extrapolation'
      case (401);  name = 'inlet: total temperature and pressure'
      case (402);  name = 'inlet: total temperature, total pressure in time'
      case (403);  name = 'inlet: mass flux and total temperature'
      case (404);  name = 'inlet: mass flux and static temperature'
      case (405);  name = 'inlet: supersonic'
      case (406);  name = 'outlet: back pressure'
      case (407);  name = 'ambient'
      case (408);  name = 'inlet: velocity and static temperature'
      case (410);  name = 'assigned state in time'
      case (420);  name = 'inlet: choked nozzle'
      case (501);  write(name,'(A,I0,A)') 'manifold ', bc%gid, merge(' (outlet)', ' (inlet) ', bc%role == 1)
      case default; name = 'unknown'
      end select

    end function Type_Name

  end subroutine Print_BC_Summary

end module MOSE_Q1D_IO_BC
