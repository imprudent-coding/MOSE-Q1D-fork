# CMake project file for 'MOSE-Q1D'

cmake_minimum_required(VERSION 3.23)

# Name the code
set(solver MOSE-Q1D)

project (${solver} LANGUAGES Fortran CXX C)

# -------- Libraries and the releases MOSE-Q1D is tested with --------
# - ORION, OSLO and FLINT. Required by a range of releases with semver_dependency of cmake/SemVerDeps.cmake.
# Standalone, each release is checked out in lib/<NAME>, out of the build folder, and kept in deps.lock (both git
# ignored); -DSEMVER_UPDATE=ALL selects the newest ones again. FLINT requires ORION and OSLO too: the ranges here
# must overlap those of FLINT.
set(MOSE_Q1D_ORION_VERSION 2.1)
set(MOSE_Q1D_OSLO_VERSION 1.1)
set(MOSE_Q1D_FLINT_VERSION 2.1)
set(MOSE_Q1D_ORION_URL https://github.com/MarcoGrossi92/ORION.git)
set(MOSE_Q1D_OSLO_URL  https://github.com/MarcoGrossi92/OSLO.git)
set(MOSE_Q1D_FLINT_URL https://github.com/MarcoGrossi92/FLINT.git)
# - FiNeR. Directly pinned at one release, the submodule lib/FiNeR (bump the gitlink and the tag together).
set(MOSE_Q1D_FINER_TAG v2.3.0)
# FiNeR's own dependencies (cmake/FiNeRDependencies.cmake). FREE fetches them as FiNeR's author does
# (`fobis fetch`: the default branch of each); BACKUP checks out the releases below. When an upstream change breaks
# MOSE-Q1D, set BACKUP here and commit it, or configure one build with -DMOSE_Q1D_FINER_DEPS=BACKUP (kept in its cache
# until -UMOSE_Q1D_FINER_DEPS).
if (NOT DEFINED MOSE_Q1D_FINER_DEPS)
  set(MOSE_Q1D_FINER_DEPS "FREE")
endif()
set(MOSE_Q1D_FINER_BACKUP_PINS
  "PENF=v2.0.1"
  "StringiFor=v1.8.0"
  "FACE=v1.1.17"
  "FLAP=v2.5.3"
  "BeFoR64=v1.2.4")

if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)

  set(CMAKE_VERBOSE_MAKEFILE FALSE)
  # seach path for cmake modules
  set(CMAKE_MODULE_PATH "${CMAKE_SOURCE_DIR}/cmake/")

  # Options the user may choose
  OPTION(USE_OPENMP "Use OpenMP for parallelization" OFF)
  # Interprocedural (link-time) optimization. It self-disables if unsupported.
  OPTION(USE_IPO "Use interprocedural optimization in RELEASE builds" ON)
  # Binary Tecplot files (.szplt) through TecIO, built by ORION
  OPTION(USE_TECIO "Use TecIO for binary Tecplot files" OFF)
  # MOSE-Q1D has no MPI parallelization: the libraries, whose default may differ, are built without it too
  set(USE_MPI OFF)

  # Compile flags for DEBUG, RELEASE, and TESTING
  INCLUDE(${CMAKE_MODULE_PATH}/SetFortranFlags.cmake)

  # Locate and set parallelization libraries
  INCLUDE(${CMAKE_MODULE_PATH}/SetParallelizationLibrary.cmake)

  # Set directories
  include(GNUInstallDirs)
  set (CMAKE_Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/modules")

  # Libraries building
  # An external clone given by a relative path is taken from the source folder
  foreach(_name ORION OSLO FLINT FINER)
    if (FETCHCONTENT_SOURCE_DIR_${_name})
      get_filename_component(FETCHCONTENT_SOURCE_DIR_${_name} "${FETCHCONTENT_SOURCE_DIR_${_name}}" ABSOLUTE
                             BASE_DIR "${CMAKE_CURRENT_SOURCE_DIR}")
    endif()
  endforeach()
  # All three required before any is made available, as FLINT requires ORION and OSLO too
  include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/SemVerDeps.cmake)
  semver_dependency(OSLO GIT_REPOSITORY ${MOSE_Q1D_OSLO_URL} VERSION ${MOSE_Q1D_OSLO_VERSION} GIT_SUBMODULES ""
                    SOURCE_DIR lib/OSLO)
  semver_dependency(ORION GIT_REPOSITORY ${MOSE_Q1D_ORION_URL} VERSION ${MOSE_Q1D_ORION_VERSION} SOURCE_DIR lib/ORION)
  semver_dependency(FLINT GIT_REPOSITORY ${MOSE_Q1D_FLINT_URL} VERSION ${MOSE_Q1D_FLINT_VERSION} GIT_SUBMODULES ""
                    SOURCE_DIR lib/FLINT)
  # The three libraries and FiNeR with its dependencies, the checks of all, and FetchContent_MakeAvailable
  include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/AddLibraries.cmake)

else()

  # Part of a larger project, which gives MOSE-Q1D its libraries. When that project selected one of ORION, OSLO and FLINT
  # with SemVerDeps, its release is checked against MOSE-Q1D's requirement; nothing is added here.
  foreach(_lib ORION OSLO FLINT)
    string(TOUPPER "${_lib}" _LIB)
    get_property(_mose_q1d_selected GLOBAL PROPERTY SEMVER_${_LIB}_SOURCE SET)
    if (_mose_q1d_selected)
      include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/SemVerDeps.cmake)
      semver_dependency(${_lib} GIT_REPOSITORY ${MOSE_Q1D_${_LIB}_URL} VERSION ${MOSE_Q1D_${_LIB}_VERSION})
    endif()
  endforeach()

endif()

# Build library
add_subdirectory(src/lib)

# Build application (only if this file has not been called by another CMakeLists)
if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
  add_subdirectory(src/app)

  # Testing
  enable_testing()
  add_subdirectory(test)
endif()
