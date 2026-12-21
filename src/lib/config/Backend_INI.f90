module MOSE_Q1D_Backend_INI
  implicit none
  private
  public :: Load_Ini, Scan_Ini, Lists_Changed

  integer :: probes_start = 0

contains

  !> Gives every key of the registry the value input.ini holds
  subroutine Load_Ini(fini)
    use MOSE_Q1D_Input_Registry, only: reg
    use Finer, only: file_ini, err_option_vals
    implicit none
    type(file_ini), intent(in) :: fini
    integer :: i, error, error_text
    character(len=:), allocatable :: text

    do i = 1, reg%size
      error = 1
      if (associated(reg%params(i)%value%i)) then
        call fini%get(reg%params(i)%section, reg%params(i)%name, val=reg%params(i)%value%i, error=error)
      else if (associated(reg%params(i)%value%r)) then
        call fini%get(reg%params(i)%section, reg%params(i)%name, val=reg%params(i)%value%r, error=error)
      else if (associated(reg%params(i)%value%l)) then
        call fini%get(reg%params(i)%section, reg%params(i)%name, val=reg%params(i)%value%l, error=error)
      else if (associated(reg%params(i)%value%s)) then
        call fini%get(reg%params(i)%section, reg%params(i)%name, val=reg%params(i)%value%s, error=error)
      else if (associated(reg%params(i)%value%iarr)) then
        call fini%get(reg%params(i)%section, reg%params(i)%name, val=reg%params(i)%value%iarr, error=error)
      else if (associated(reg%params(i)%value%rarr)) then
        call fini%get(reg%params(i)%section, reg%params(i)%name, val=reg%params(i)%value%rarr, error=error)
      end if
      if (error == 0) reg%params(i)%is_set = .true.
      reg%params(i)%unread = ( error == err_option_vals )
      if (allocated(reg%params(i)%text)) deallocate(reg%params(i)%text)
      call fini%get_string(section_name=reg%params(i)%section, option_name=reg%params(i)%name, val=text, error=error_text)
      if (error_text == 0) reg%params(i)%text = text
      if (error == 0 .and. error_text == 0 .and. &
          (associated(reg%params(i)%value%i) .or. associated(reg%params(i)%value%iarr))) then
        if (scan(text, '.eEdDqQ') > 0) reg%params(i)%unread = .true.
      end if
    end do

  end subroutine Load_Ini


  !> The probes of input.ini, whose sections the registry must know before the values are read
  subroutine Scan_Ini(fini, nprobes, probes_name)
    use Finer, only: file_ini
    use MOSE_Q1D_Parameters_m, only: codename
    use IR_precision, only: str
    implicit none
    type(file_ini), intent(in) :: fini
    integer, intent(out) :: nprobes
    character(len=16), allocatable, intent(out) :: probes_name(:)
    integer :: error, i

    nprobes = Count_Probes(fini)
    probes_start = nprobes
    allocate(probes_name(nprobes))
    do i = 1, nprobes
      call fini%get(section_name=trim(codename)//'-Probes', option_name='probe'//trim(str(.true.,i)), &
                    val=probes_name(i), error=error)
    end do

  end subroutine Scan_Ini


  integer function Count_Probes(fini) result(n)
    use Finer, only: file_ini
    use MOSE_Q1D_Parameters_m, only: codename, llen
    use IR_precision, only: str
    implicit none
    type(file_ini), intent(in) :: fini
    character(len=llen) :: wholestring
    integer :: error

    n = 0
    do
      call fini%get(section_name=trim(codename)//'-Probes', option_name='probe'//trim(str(.true.,n+1)), &
                    val=wholestring, error=error)
      if (error /= 0) exit
      n = n + 1
    end do

  end function Count_Probes


  !> An error when input.ini, read again, holds more probes than at the set-up
  function Lists_Changed(fini) result(out)
    use Finer, only: file_ini
    use MOSE_Q1D_Parameters_m, only: codename
    implicit none
    type(file_ini), intent(in) :: fini
    character(len=:), allocatable :: out

    out = ''
    if (Count_Probes(fini) > probes_start) &
      out = '[ERROR] input.ini, ['//trim(codename)//'-Probes]: probes cannot be added during the run'

  end function Lists_Changed

end module MOSE_Q1D_Backend_INI
