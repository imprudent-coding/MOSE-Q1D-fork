module MOSE_Q1D_Mod_Space
  implicit none
  private
  public :: Setup_Space_Scheme

contains

  subroutine Setup_Space_Scheme()
    use MOSE_Q1D_Config_Types_m, only: obj_space_scheme
    implicit none
    character(len=len(obj_space_scheme%flux_limiter)) :: limiter

    limiter = obj_space_scheme%flux_limiter

    if (index(obj_space_scheme%space_reconstruction,'MUSCL') > 0) then
      obj_space_scheme%description = 'MUSCL'
      obj_space_scheme%second_order = .true.
      if (len_trim(limiter) == 0 .or. limiter == 'none') then
        limiter = 'vanleer'
        obj_space_scheme%warning_message = &
          '[WARNING] You have specified MUSCL reconstruction but not a flux limiter. Van Leer by default.'
      end if
    else
      obj_space_scheme%description = 'First-order'
      obj_space_scheme%second_order = .false.
      if (len_trim(limiter) > 0 .and. limiter /= 'none') then
        obj_space_scheme%warning_message = &
          '[WARNING] Flux limiter specified but MUSCL reconstruction is not enabled. Ignoring flux limiter.'
      end if
      limiter = ''
    end if

    call Assign_Limiter(limiter, obj_space_scheme%limiter_name)

  end subroutine Setup_Space_Scheme


  subroutine Assign_Limiter(key, name)
    use MOSE_Q1D_Lib_Limiters
    implicit none
    character(len=*), intent(in)  :: key
    character(len=*), intent(out) :: name

    name = ''
    select case (key)
    case default
      rlimiter => rlimiter_IORD
    case ('minmod')
      rlimiter => rlimiter_MINMOD
      name = 'Min-Mod'
    case ('vanleer')
      rlimiter => rlimiter_VANLEER
      name = 'Van Leer'
    case ('vanalbada')
      rlimiter => rlimiter_VANALBADA
      name = 'Van Albada'
    case ('mc')
      rlimiter => rlimiter_MC
      name = 'Monotonized Central (MC)'
    case ('superbee')
      rlimiter => rlimiter_SB
      name = 'Super-Bee'
    end select

  end subroutine Assign_Limiter

end module MOSE_Q1D_Mod_Space
