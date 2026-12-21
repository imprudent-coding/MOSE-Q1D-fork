!> FLINT wrapper to load the thermodynamic data of the phase
module MOSE_Q1D_Load_Thermo
  implicit none
  private
  public :: Load_Thermo

contains

  subroutine Load_Thermo()
    use MOSE_Q1D_Config_Types_m,       only: obj_thermo
    use MOSE_Q1D_Global_m,             only: nsc, MOSE_Q1D_phase_prefix
    use FLINT_Load_ThermoTransport, only: read_idealgas_thermo
    use FLINT_Lib_Thermodynamic,    only: FLINT_phase_prefix, ns
    implicit none
    integer :: error

    obj_thermo%warning_message = 'none'
    obj_thermo%error_message   = 'none'
    obj_thermo%description     = 'none'

    FLINT_phase_prefix = MOSE_Q1D_phase_prefix
    error = read_idealgas_thermo( 'INPUT' )

    select case (error)
      case (0, 5)
        obj_thermo%description = 'Thermally perfect gas'
      case (1)
        obj_thermo%error_message = '[ERROR] Phase file (phase.txt) not found'
      case (2)
        obj_thermo%error_message = '[ERROR] Phase file (phase.txt) found but could not be read'
      case (3)
        obj_thermo%error_message = '[ERROR] Thermo table file not found'
      case (4)
        obj_thermo%error_message = '[ERROR] Thermo table file found but could not be read'
      case (6)
        obj_thermo%error_message = '[ERROR] Composition file found but could not be read'
      case default
        obj_thermo%error_message = '[ERROR] Unknown error loading thermodynamic data'
    end select

    nsc = ns ! Number of species, from FLINT

  end subroutine Load_Thermo

end module MOSE_Q1D_Load_Thermo
