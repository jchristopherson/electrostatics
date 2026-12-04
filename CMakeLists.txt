# Master CMAKE Build Script
cmake_minimum_required(VERSION 3.24)
project(
    electrostatics
    LANGUAGES Fortran C CXX
    VERSION 2.2.0
)
set(CMAKE_Fortran_STANDARD 2018)
set(CMAKE_Fortran_STANDARD_REQUIRED TRUE)

# Confgiure everything
add_subdirectory(configure)

# Source
add_subdirectory(src)

# Allow for parallel execution of do concurrent loops
if (CMAKE_Fortran_COMPILER_ID STREQUAL "IntelLLVM" OR 
    CMAKE_Fortran_COMPILER_ID STREQUAL "Intel")
    # Intel Compiler
    target_compile_options(${PROJECT_NAME} PRIVATE -parallel)
else()
    # Fallback to GFortran
    include(ProcessorCount)
    ProcessorCount(PROCESSOR_COUNT)
    if (PROCESSOR_COUNT EQUAL 0)
        # Processor count could not be determined - default to 1
        set(PROCESSOR_COUNT 1)
    endif()
    message(STATUS "Processor Count: ${PROCESSOR_COUNT}")
    target_compile_options(${PROJECT_NAME} PRIVATE 
        -ftree-parallelize-loops=${PROCESSOR_COUNT}
    )
endif()

# Installation Instructions
install(
  EXPORT ${PROJECT_NAME}-targets
  NAMESPACE ${PROJECT_NAME}::
  DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/${PROJECT_NAME}"
)

# Testing
option(BUILD_TESTING "Build tests")
include(CTest)
message(STATUS "Build ELECTROSTATICS tests: ${BUILD_TESTING}")
if (BUILD_TESTING)
    enable_testing()
    add_subdirectory(test)
endif()

# Examples
option(BUILD_ELECTROSTATICS_EXAMPLES "Build ELECTROSTATICS examples")
message(STATUS "Build ELECTROSTATICS examples: ${BUILD_ELECTROSTATICS_EXAMPLES}")
if (BUILD_ELECTROSTATICS_EXAMPLES)
    add_subdirectory(examples)
endif()