file(GLOB_RECURSE MOSE_Q1D_SRC
    CONFIGURE_DEPENDS
    *.f90 *.c
)

add_library(MOSE-Q1DL ${MOSE_Q1D_SRC} ${FLINT_SRC})
add_library(MOSE-Q1DL::MOSE-Q1DL ALIAS MOSE-Q1DL)
target_link_libraries(MOSE-Q1DL PRIVATE FiNeR::FiNeR ORION)
link_FLINT_dependencies(MOSE-Q1DL)

target_include_directories(MOSE-Q1DL INTERFACE $<BUILD_INTERFACE:${CMAKE_Fortran_MODULE_DIRECTORY}>)

IF(USE_OPENMP)
    # The imported target propagates compile and link flags to every consumer of MOSE-Q1DL
    target_link_libraries(MOSE-Q1DL PUBLIC OpenMP::OpenMP_Fortran)
ENDIF(USE_OPENMP)
