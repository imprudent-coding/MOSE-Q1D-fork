!> Gas-phase chemistry of the cells of a block: finite-rate kinetics (FLINT mechanism, OSLO integrator, Strang split
!> from the convection) and chemical equilibrium (CEA solver of FLINT).
module MOSE_Q1D_Lib_Chemistry
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use MOSE_Q1D_Parameters_m, only: llen
  implicit none
  private
  public :: Setup_Chemistry, Chemistry_Newstate, Chemistry_Equilibrium

  !> Below this fraction of rho a negative species density is a failure of the integration
  real(R8), parameter :: nonphysical_rho_s = 1.0e-2_R8

contains

  subroutine Setup_Chemistry()
    use MOSE_Q1D_Config_Types_m,     only: obj_chemistry
    use MOSE_Q1D_Global_m,           only: nsc, MOSE_Q1D_phase_prefix
    use FLINT_Lib_Thermodynamic,  only: species_composition
    use FLINT_Lib_Chemistry_wdot, only: Assign_Mechanism
    use FLINT_Lib_Chemistry_rhs,  only: set_analytical_jacobian
    use FLINT_CEA_setup,          only: CEA_initialize_global
    use oslo,                     only: Setup_ODEsolver
    use strings,                  only: parse
    implicit none
    character(len=llen) :: args(llen/2 + 1), nochem_str
    integer :: ios, i, nblocks
    logical :: elements

    obj_chemistry%use_strang = .false.
    obj_chemistry%imodel = 0

    select case (trim(obj_chemistry%model))
    case ('equilibrium')
      elements = allocated(species_composition)
      if (elements) elements = size(species_composition, 1) > 0
      if (elements) then
        call CEA_initialize_global()
      else
        obj_chemistry%error_message = '[ERROR] chemistry = equilibrium needs the elements of the species, from INPUT/'// &
                                      trim(MOSE_Q1D_phase_prefix)//'composition.txt: none was read'
      end if
      obj_chemistry%imodel = 2
    case ('finite-rate')
      if (.not. obj_chemistry%info_found) then
        obj_chemistry%error_message = '[ERROR] chemistry = finite-rate needs the reaction mechanism, INPUT/'// &
                                      trim(MOSE_Q1D_phase_prefix)//'chemistry-info.txt: the file cannot be opened'
      else
        call Assign_Mechanism(obj_chemistry%mechanism_name)
        call set_analytical_jacobian(obj_chemistry%analytical_jacobian)
        obj_chemistry%iopt = 0
        obj_chemistry%iopt(1) = obj_chemistry%max_ode_steps
        call Setup_ODEsolver(N=(nsc+1), solver=obj_chemistry%ode_name, RT=obj_chemistry%RT, AT=obj_chemistry%AT, &
                             iopt=obj_chemistry%iopt)
      end if
      obj_chemistry%use_strang = .true.
      obj_chemistry%imodel = 1
    case default
      return
    end select

    ! Blocks without chemistry
    if (allocated(obj_chemistry%no_chem_list)) deallocate(obj_chemistry%no_chem_list)
    nochem_str = trim(adjustl(obj_chemistry%exclude_blocks_str))
    if (nochem_str == 'none') then
      allocate(obj_chemistry%no_chem_list(0))
    else
      args = ''
      call parse(nochem_str, ' ', args)
      nblocks = count(args /= '')
      allocate(obj_chemistry%no_chem_list(nblocks))
      do i = 1, nblocks
        read(args(i), *, iostat=ios) obj_chemistry%no_chem_list(i)
        if (ios == 0) then
          if (obj_chemistry%no_chem_list(i) < 1) ios = 1
        end if
        if (ios /= 0) then
          obj_chemistry%error_message = '[ERROR] input.ini, exclude-blocks = '//trim(nochem_str)//': "'// &
                                        trim(args(i))//'" is not a block number'
          exit
        end if
      end do
    end if

  end subroutine Setup_Chemistry


  !> Integrates the kinetics of every cell of a block, at constant volume, over its time step
  subroutine Chemistry_Newstate ( P, dt, ni, block_id )
    use MOSE_Q1D_Global_m,          only: nsc, np, nprim, gc
    use MOSE_Q1D_Stop_m,            only: Stop_All
    use FLINT_Lib_Chemistry_rhs, only: rhs_native, jac_native, IJAC_chem
    use FLINT_Lib_Thermodynamic, only: f_Rtot
    use oslo,                    only: Run_ODESolver
    implicit none
    integer, intent(in)     :: ni, block_id
    real(R8), intent(in)    :: dt(ni)
    real(R8), intent(inout) :: P(nprim, 1-gc:ni+gc)
    real(R8) :: Z(nsc+1), t0, dtchem, rho
    integer  :: i, s, err, failed, failed_code
    character(len=200) :: msg

    failed = huge(failed)
    failed_code = 0

    !$omp parallel do default(shared) private(i, s, Z, t0, dtchem, rho, err) schedule(dynamic, 4)
    do i = 1, ni
      rho = sum( P(1:nsc,i) )
      Z(1:nsc) = P(1:nsc,i)
      Z(nsc+1) = P(np,i) / (rho*f_Rtot(Z(1:nsc)))
      t0 = 0._R8
      dtchem = dt(i)
      call Run_ODESolver ( nsc+1, t0, dtchem, Z, rhs_native, jac_native, IJAC_chem, err )
      if ( Integration_Failed(err) .or. Nonphysical(Z, rho) ) then
        !$omp critical (mose_q1d_chemistry_failure)
        if (i < failed) then
          failed = i
          failed_code = err
        end if
        !$omp end critical (mose_q1d_chemistry_failure)
        cycle
      end if
      do s = 1, nsc
        Z(s) = max( Z(s), 1.0e-20_R8 )
        P(s,i) = Z(s)
      end do
      P(np,i) = rho*f_Rtot(Z(1:nsc))*Z(nsc+1)
    end do
    !$omp end parallel do

    if (failed <= ni) then
      write(msg,'(A,I0,A,I0,A,I0,A,ES12.4,A)') '[ERROR] chemistry integration failed in block ', block_id, ', cell ', &
        failed, ' (solver code ', failed_code, ', time step ', dt(failed), ' s)'
      call Stop_All(msg)
    end if

  end subroutine Chemistry_Newstate


  !> Brings every cell of a block to chemical equilibrium at its temperature and composition
  subroutine Chemistry_Equilibrium ( P, ni )
    use MOSE_Q1D_Global_m,          only: nsc, np, nprim, gc
    use FLINT_CEA_solver,        only: CEA_solve
    use FLINT_Lib_Thermodynamic, only: f_Rtot
    implicit none
    integer, intent(in)     :: ni
    real(R8), intent(inout) :: P(nprim, 1-gc:ni+gc)
    real(R8) :: rho, temp, teq, yeq(nsc), departure
    integer  :: i, s

    do i = 1, ni
      rho  = sum( P(1:nsc,i) )
      temp = P(np,i)/(rho*f_Rtot(P(1:nsc,i)))
      call CEA_solve(temp, P(1:nsc,i), teq, yeq)

      departure = abs(teq - temp)/teq
      do s = 1, nsc
        if (yeq(s) > 1.0e-20_R8) departure = max(departure, abs(yeq(s) - P(s,i)/rho) / yeq(s))
      end do
      if (departure < 1.0e-2_R8) cycle

      do s = 1, nsc
        P(s,i) = max( yeq(s), 1.0e-20_R8 )*rho
      end do
      P(np,i) = rho*f_Rtot(P(1:nsc,i))*teq
    end do

  end subroutine Chemistry_Equilibrium


  logical function Integration_Failed ( code )
    use MOSE_Q1D_Config_Types_m, only: obj_chemistry
    implicit none
    integer, intent(in) :: code

    if ( trim(obj_chemistry%ode_name) == 'dodesol' ) then
      Integration_Failed = code /= 0
    else
      Integration_Failed = code < 0
    end if

  end function Integration_Failed


  logical function Nonphysical ( Z, rho )
    use MOSE_Q1D_Global_m, only: nsc
    use MOSE_Q1D_Finite_m, only: Not_Finite
    implicit none
    real(R8), intent(in) :: Z(:), rho

    Nonphysical = any(Not_Finite(Z(1:nsc+1)))
    if (.not. Nonphysical) Nonphysical = Z(nsc+1) <= 0._R8 .or. any(Z(1:nsc) < -nonphysical_rho_s*rho)

  end function Nonphysical

end module MOSE_Q1D_Lib_Chemistry
