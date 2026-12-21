# Turns on OpenMP

IF (USE_OPENMP)
    # Find OpenMP
    FIND_PACKAGE (OpenMP REQUIRED)
    message(STATUS "OpenMP enabled")
ELSE ()
    SET (OMP_NUM_PROCS 0 CACHE
         STRING "Number of processors OpenMP may use" FORCE)
    UNSET (OpenMP_Fortran_FLAGS CACHE)
    UNSET (GOMP_Fortran_LINK_FLAGS CACHE)
ENDIF ()
