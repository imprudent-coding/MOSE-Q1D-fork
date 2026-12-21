function(add_fortran_executable target source)

  add_executable(${target} ${source})
  set_target_properties(${target} PROPERTIES LINKER_LANGUAGE Fortran)
  target_link_libraries(${target} PRIVATE MOSE-Q1DL FiNeR::FiNeR)

  target_include_directories(${target} PRIVATE
      $<BUILD_INTERFACE:${CMAKE_Fortran_MODULE_DIRECTORY}>)

  if (USE_OPENMP)
    target_link_libraries(${target} PRIVATE OpenMP::OpenMP_Fortran)
  endif()

endfunction()

set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_SOURCE_DIR}/bin)

add_fortran_executable(${solver} "main.f90")
add_fortran_executable(DocGen "docgen.f90")
