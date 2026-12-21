!> Writes docs/user-guide/reference/registry.md from the parameters of the input registry (run from the repository root)
program MOSE_Q1D_docgen
  use MOSE_Q1D_Global_m,        only: nsc
  use MOSE_Q1D_Config_Types_m,  only: obj_chemistry
  use MOSE_Q1D_Read_Sim_Param,  only: Register_Sim_Param
  use MOSE_Q1D_Read_IO,         only: Register_IO_Fields, Register_Probes
  use MOSE_Q1D_Read_Numerics,   only: Register_Numerics
  use MOSE_Q1D_Read_Physics,    only: Register_Physics
  use MOSE_Q1D_Input_Registry,  only: reg
  implicit none
  character(len=16) :: probes_name(1)

  nsc = 1
  allocate(obj_chemistry%RT(1:nsc+1), obj_chemistry%AT(1:nsc+1))
  probes_name(1) = '<probe-name>'

  call Register_Sim_Param()
  call Register_IO_Fields()
  call Register_Probes(1, probes_name)
  call Register_Numerics()
  call Register_Physics()
  call reg%generate_markdown('docs/user-guide/reference/registry.md')
  write(*,'(A)') 'Written docs/user-guide/reference/registry.md'

end program MOSE_Q1D_docgen
