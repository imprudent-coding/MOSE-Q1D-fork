# ---------------------------------------------------------------------------
#  CTest definitions of MOSE-Q1D: one ctest per case or check.
#
#  Every test is a Python script (numpy) registered with mose_q1d_test(): a name, a one-line DESC, the KIND of check and
#  its LABELS. It runs the MOSE-Q1D of this build in folders under <build>/test-work and ends with a non-zero status when
#  a check fails.
#
#  Labels: the kind (exact order identity invariant contract reference), the area (physics numerics implementation)
#  and, for every test, the tier: light (under 5 s, run by the pre-push hook) or medium.
# ---------------------------------------------------------------------------

find_package(Python3 COMPONENTS Interpreter)
if(NOT Python3_Interpreter_FOUND)
    message(WARNING "Python3 not found: the tests are not registered")
    return()
endif()

#  mose_q1d_test(<Name> SCRIPT <file of test/> DESC "<what it checks>" KIND <kind> LABELS <labels> [PROCESSORS <n>])
function(mose_q1d_test NAME)
    cmake_parse_arguments(T "" "SCRIPT;DESC;KIND;PROCESSORS" "LABELS" ${ARGN})
    if(NOT T_SCRIPT OR NOT T_DESC OR NOT T_KIND OR NOT T_LABELS)
        message(FATAL_ERROR "mose_q1d_test(${NAME}): SCRIPT, DESC, KIND and LABELS are required")
    endif()
    if(NOT T_KIND MATCHES "^(exact|order|identity|invariant|contract|reference)$")
        message(FATAL_ERROR "mose_q1d_test(${NAME}): unknown KIND '${T_KIND}'")
    endif()
    add_test(NAME ${NAME}
             COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/${T_SCRIPT}")
    set(_env "MOSE_Q1D_BIN=$<TARGET_FILE:MOSE-Q1D>" "MOSE_Q1D_TEST_WORK=${CMAKE_BINARY_DIR}/test-work/${NAME}"
             "OMP_NUM_THREADS=1" "KMP_STACKSIZE=100M" "PYTHONDONTWRITEBYTECODE=1")
    set_tests_properties(${NAME} PROPERTIES ENVIRONMENT "${_env}" LABELS "${T_KIND};${T_LABELS}" TIMEOUT 900)
    if(T_PROCESSORS)
        set_tests_properties(${NAME} PROPERTIES PROCESSORS ${T_PROCESSORS})
    endif()
endfunction()

mose_q1d_test(Verification.Sod79 SCRIPT 1D/Sod79/verify.py KIND exact LABELS physics light
    DESC "Sod shock tube against the exact solution, L1 errors and order")
mose_q1d_test(Verification.Ein91 SCRIPT 1D/Ein91/verify.py KIND exact LABELS physics light
    DESC "Einfeldt 1-2-0-3 problem against the exact solution")
mose_q1d_test(Verification.Nozzle SCRIPT 1D/nozzle/verify.py KIND order LABELS physics medium
    DESC "Converging-diverging duct against the exact quasi-1D solution, second order")
mose_q1d_test(Verification.Fer14 SCRIPT 1D/Fer14/verify.py KIND reference LABELS physics medium
    DESC "Finite-rate reactive shock tube against published profiles")
mose_q1d_test(BoundaryConditions SCRIPT checks/boundary_conditions.py KIND exact LABELS numerics medium
    DESC "Inlets, outlets, profile, connection, wall, periodic and manifold conditions")
mose_q1d_test(Chemistry.Reactor SCRIPT checks/chemistry.py KIND invariant LABELS physics light
    DESC "Finite-rate chemistry of a closed duct reaches the equilibrium state")
mose_q1d_test(Implementation.ManySpecies SCRIPT checks/many_species.py KIND exact LABELS implementation light
    DESC "An inlet with the mass fractions of 100 species fills the duct with its composition")
mose_q1d_test(Implementation.Restart SCRIPT checks/restart.py KIND identity LABELS implementation medium
    DESC "A restarted run gives the bytes of the uninterrupted one")
mose_q1d_test(Implementation.OpenMP SCRIPT checks/openmp.py KIND identity LABELS implementation medium PROCESSORS 4
    DESC "Results independent of the number of OpenMP threads")
mose_q1d_test(Implementation.Inputs SCRIPT checks/inputs.py KIND contract LABELS implementation light
    DESC "A wrong set-up stops the run and names what is wrong")
