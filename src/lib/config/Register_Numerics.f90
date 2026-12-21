module MOSE_Q1D_Read_Numerics
  use MOSE_Q1D_Config_Types_m
  use MOSE_Q1D_Input_Registry
  use MOSE_Q1D_Parameters_m, only: codename
  implicit none
  private
  public :: Register_Numerics

contains

  subroutine Register_Numerics()
    implicit none
    character(len=:), allocatable :: section

    section = trim(codename)//'-Numerics'

    call reg%add(section, 'time-scheme', obj_time_scheme%solver_type, 'euler', 'Time integration solver', &
                 'euler, RK2, RK3', .true., KEY_FIXED)
    call reg%add(section, 'cfl', obj_time_scheme%cfl, '0.5', 'CFL number of the convective spectral radius', &
                 '> 0', .true., KEY_TAKEN)
    call reg%add(section, 'cfl-rise-threshold', obj_time_scheme%rampa_cfl_iter, '0', 'CFL rise threshold', &
                 '>= 0', .false., KEY_TAKEN)
    call reg%add(section, 'time-accurate', obj_time_scheme%time_accurate, '.false.', 'Time accurate switch', &
                 'logical', .true., KEY_FIXED)
    call reg%add(section, 'integration-variables', obj_time_scheme%integration_variables, 'cons', &
                 'Integration variables: cons, prim (linearised primitive update)', 'cons, prim', .false., KEY_FIXED)
    call reg%add(section, 'space-reconstruction', obj_space_scheme%space_reconstruction, '', 'Space reconstruction method', &
                 'MUSCL, first-order', .true., KEY_FIXED)
    call reg%add(section, 'flux-limiter', obj_space_scheme%flux_limiter, '', &
                 'Flux limiter for MUSCL reconstruction (van Leer if omitted; ignored with first-order)', &
                 'vanalbada, minmod, superbee, vanleer, mc', .false., KEY_FIXED)
    call reg%add(section, 'riemann-solver', obj_riemann%solver, 'HLLC', 'Riemann solver', &
                 'HLLC, HLLC+Tramel, HLLC+Chen, HLLE, HLLE++, SLAU, SLAU2, LMRoe, MiczekRoe, AUSM+, AUSM+M, LLF, Rusanov, exact', .false., KEY_FIXED)
    call reg%add(section, 'shock-detector', obj_riemann%shock_detector, '', &
                 'Pressure sensor that weighs the reconstruction slopes and the AUSM+M dissipation (AUSM+M: Chen when omitted)', 'Tramel, Chen', .false., KEY_FIXED)
    call reg%add(section, 'riemann-options-Mco', obj_riemann%Mco, '0.0', 'Low-Mach acoustic-dissipation cutoff Mach (floor)', &
                 '>= 0', .false., KEY_TAKEN)

    call reg%add(trim(codename)//'-Geometry', 'cross-section', obj_geometry%cross_section, 'round-y', &
                 'Cross section of the duct, from the mesh: round-y, round-z (radius = largest |y| or |z| of the nodes of '// &
                 'a station), rectangular (height in y times width in z)', 'round-y, round-z, rectangular', .false., KEY_FIXED)

  end subroutine Register_Numerics

end module MOSE_Q1D_Read_Numerics
