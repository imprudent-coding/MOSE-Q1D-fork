!> The solver as an object, for the application and for programs that drive it
module MOSE_Q1D_Procedures_m
  use MOSE_Q1D_Wrap_Setup
  use MOSE_Q1D_Wrap_Solve
  use MOSE_Q1D_Wrap_Postprocess
  implicit none

  type :: MOSE_Q1D_type
  contains
    procedure, nopass :: setup       => MOSE_Q1D_setup
    procedure, nopass :: solve       => MOSE_Q1D_solve
    procedure, nopass :: postprocess => MOSE_Q1D_postprocess
  end type MOSE_Q1D_type

end module MOSE_Q1D_Procedures_m
