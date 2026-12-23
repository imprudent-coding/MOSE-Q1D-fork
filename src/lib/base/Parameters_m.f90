module MOSE_Q1D_Parameters_m

  implicit none

  integer, parameter  :: hlen=32768   !< lines and name lists with an entry per species
  integer, parameter  :: llen=256
  integer, parameter  :: clen=16
  character(len=clen) :: codename = 'MOSE-Q1D'

  integer, dimension(6,3), parameter ::  guide  = reshape( [ 1, 0, 0, &
                                                            -1, 0, 0, &
                                                             0, 1, 0, &
                                                             0,-1, 0, &
                                                             0, 0, 1, &
                                                             0, 0,-1  ] , shape(guide), order=[2,1] )

end module MOSE_Q1D_Parameters_m