module MOSE_Q1D_Mod_Explicit
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use MOSE_Q1D_Advanced_Types_m
  use MOSE_Q1D_Global_m
  implicit none
  private
  public :: Explicit_Step

  !> Time of the Runge-Kutta stages, as a fraction of the step
  real(R8), parameter :: RKtheta(3,3) = reshape([ 0._R8, 0._R8,  0._R8, &
                                                  0._R8, 1._R8,  0._R8, &
                                                  0._R8, 1._R8, 0.5_R8 ], shape(RKtheta), order=[2,1])

contains

  !> One time step (time-accurate) or iteration (steady, local time steps)
  subroutine Explicit_Step ( domain, External_Function )
    use MOSE_Q1D_Config_Types_m,  only: obj_time_scheme, obj_chemistry, obj_sim_param
    use MOSE_Q1D_Mod_dt,          only: Compute_dt, Set_Global_dt
    use MOSE_Q1D_Mod_Fluxes,      only: Assemble_Residual
    use MOSE_Q1D_Lib_Newstate,    only: Newstate
    use MOSE_Q1D_Lib_Chemistry,   only: Chemistry_Newstate, Chemistry_Equilibrium
    implicit none
    type(MOSE_Q1D_domain_type), intent(inout) :: domain
    external :: External_Function
    integer  :: i_rk, i_strang, b
    real(R8) :: time_old, time_new

    domain%iter = domain%iter + 1
    obj_sim_param%iter_from_call = obj_sim_param%iter_from_call + 1
    time_old = domain%time

    call Compute_dt ( domain, obj_time_scheme%cfl, obj_time_scheme%rampa_cfl_iter )
    if (obj_time_scheme%time_accurate) then
      call Set_Global_dt ( domain )
      domain%time = domain%time + domain%dtglobal
    end if
    time_new = domain%time

    ! Strang splitting: L = L_rk(dt/2) * L_chem(dt) * L_rk(dt/2)
    do i_strang = 1, obj_chemistry%N_strang

      if (obj_chemistry%imodel == 2) then
        do b = 1, domain%nb
          if (Reacting(b)) call Chemistry_Equilibrium ( domain%blk(b)%P, domain%blk(b)%ni )
        end do
      end if

      do b = 1, domain%nb
        domain%blk(b)%PO = domain%blk(b)%P(:,1:domain%blk(b)%ni)
      end do

      do i_rk = 1, obj_time_scheme%n_RK
        if (obj_time_scheme%time_accurate) then
          domain%time = time_old + ( real(i_strang - 1, R8) + RKtheta(obj_time_scheme%n_RK, i_rk) ) &
                                   * obj_chemistry%strangcoeff * domain%dtglobal
        end if
        call Assemble_Residual ( domain )
        call External_Function ()
        call Newstate ( domain, i_rk )
      end do

      if ( i_strang + obj_chemistry%N_strang == 3 ) then   ! after the first half step of a finite-rate run
        do b = 1, domain%nb
          if (Reacting(b)) call Chemistry_Newstate ( domain%blk(b)%P, domain%blk(b)%dtlocal, domain%blk(b)%ni, b )
        end do
      end if

    end do

    domain%time = time_new

  contains

    logical function Reacting ( block_id )
      integer, intent(in) :: block_id

      Reacting = .true.
      if (allocated(obj_chemistry%no_chem_list)) Reacting = .not. any(obj_chemistry%no_chem_list == block_id)

    end function Reacting

  end subroutine Explicit_Step

end module MOSE_Q1D_Mod_Explicit
