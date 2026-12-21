module MOSE_Q1D_Mod_Riemann
  use iso_fortran_env, only: I4 => int32, R8 => real64
  implicit none
  private
  public :: Assign_Riemann_Solver

  !> Riemann solver in use
  procedure(riemann_if), pointer, public :: Riemann => null()

  !> Interface of the Riemann solvers (that of MOSE: MOSE-Q1D gives v = w = 0 and the normal (1, 0, 0))
  abstract interface
    subroutine riemann_if(dl,ul,vl,wl,pl,al,dltot,dr,ur,vr,wr,pr,ar,drtot,beta,url,urr,nx,ny,nz,F_r,F_u,F_v,F_w,F_E)
      use iso_fortran_env, only: R8 => real64
      use MOSE_Q1D_Global_m, only: nsc
      implicit none
      real(R8), intent(in)  :: dl(nsc),ul,vl,wl,pl,al  !< densities, velocity, pressure and sound speed of the left state
      real(R8), intent(in)  :: dr(nsc),ur,vr,wr,pr,ar  !< densities, velocity, pressure and sound speed of the right state
      real(R8), intent(in)  :: dltot,drtot
      real(R8), intent(in)  :: nx, ny, nz
      real(R8), intent(in)  :: beta
      real(R8), intent(in)  :: url, urr
      real(R8), intent(out) :: F_r, F_u, F_v, F_w, F_e
    end subroutine riemann_if
  end interface

contains

  subroutine Assign_Riemann_Solver()
    use MOSE_Q1D_Config_Types_m, only: obj_riemann
    use MOSE_Q1D_Lib_Riemann_AUSM
    use MOSE_Q1D_Lib_Riemann_Godunov
    use MOSE_Q1D_Lib_Riemann_HLL
    use MOSE_Q1D_Lib_Riemann_LF
    use MOSE_Q1D_Lib_Riemann_SLAU
    use MOSE_Q1D_Lib_Riemann_Roe
    implicit none

    select case (trim(obj_riemann%solver))
    case ('AUSM+')
      Riemann => riemann_AUSMp
      obj_riemann%name = 'AUSM+'
    case ('AUSM+M')
      Riemann => riemann_AUSMp_M
      obj_riemann%name = 'AUSM+M (Chen et al. 2020)'
    case ('exact', 'Exact')
      Riemann => riemann_exact
      obj_riemann%name = 'Exact Solver'
    case ('HLLE')
      Riemann => riemann_HLLE
      obj_riemann%name = 'HLLE'
    case ('HLLC+Chen')
      Riemann => riemann_HLLCp_Chen
      obj_riemann%name = 'HLLC+ (Chen et al. 2020)'
    case ('HLLC+Tramel')
      Riemann => riemann_HLLCp_Tramel
      obj_riemann%name = 'HLLC+ (Tramel et al.)'
    case ('HLLE++')
      Riemann => riemann_HLLEpp
      obj_riemann%name = 'HLLE++ (Tramel et al.)'
    case ('LLF', 'Rusanov')
      Riemann => riemann_LLF
      obj_riemann%name = 'Local Lax-Friedrichs (Rusanov)'
    case ('SLAU')
      Riemann => riemann_SLAU
      obj_riemann%name = 'SLAU'
    case ('SLAU2')
      Riemann => riemann_SLAU2
      obj_riemann%name = 'SLAU2'
    case ('LMRoe')
      Riemann => riemann_LMRoe
      obj_riemann%name = 'Low-Mach Roe'
    case ('MiczekRoe', 'Miczek')
      Riemann => riemann_MiczekRoe
      obj_riemann%name = 'Miczek preconditioned Roe (Miczek et al. 2015)'
    case default
      Riemann => riemann_HLLC
      obj_riemann%name = 'HLLC Batten'
    end select

    if ((index(obj_riemann%name, 'AUSM+M') > 0 .or. index(obj_riemann%name, 'HLLC+ (Chen') > 0 .or. &
         index(obj_riemann%name, 'Low-Mach Roe') > 0) .and. obj_riemann%Mco <= 0._R8) then
      obj_riemann%error_message = '[ERROR] Low-Mach Riemann solver selected: riemann-options-Mco must be defined in input.'
    end if

  end subroutine Assign_Riemann_Solver

end module MOSE_Q1D_Mod_Riemann
