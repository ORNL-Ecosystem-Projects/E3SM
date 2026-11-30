# Source-level compiler rules shared by all cases, including cloned cases.

# These are set to full paths in the main CMakeLists.txt file by the project
# command. We don't want to override the full path every time we load
# the macros in the components.
if (NOT CMAKE_Fortran_COMPILER)
  if (MPILIB STREQUAL "mpi-serial")
    set(CMAKE_Fortran_COMPILER ${SFC})
    set(CMAKE_C_COMPILER ${SCC})
    set(CMAKE_CXX_COMPILER ${SCXX})
  else()
    set(CMAKE_Fortran_COMPILER ${MPIFC})
    set(CMAKE_C_COMPILER ${MPICC})
    set(CMAKE_CXX_COMPILER ${MPICXX})
  endif()
endif()

if (DEBUG)
  string(APPEND CPPDEFS " ${CPPDEFS_DEBUG}")
endif()

# Site-forced ELM compsets (including every ICB alias) use the coupler bypass
# driver. Set this after the case and machine macros so cloned cases retain it.
if (COMP_ATM STREQUAL "satm" AND COMP_LND STREQUAL "elm")
  if (NOT CPPDEFS MATCHES "(^| )-DCPL_BYPASS( |$)")
    string(APPEND CPPDEFS " -DCPL_BYPASS")
  endif()
endif()
