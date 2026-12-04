@PACKAGE_INIT@

include(CMakeFindDependencyMacro)
find_dependency(OpenMP COMPONENTS Fortran)
find_dependency(linalg 3.0 QUIET)
find_dependency(nonlin 3.1 QUIET)
find_dependency(diffeq 3.3 QUIET)
find_dependency(autodiff 1.1 QUIET)

if(NOT TARGET "@PROJECT_NAME@::@PROJECT_NAME@")
  include("${CMAKE_CURRENT_LIST_DIR}/@PROJECT_NAME@-targets.cmake")
endif()