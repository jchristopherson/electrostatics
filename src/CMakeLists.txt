# Locate the source files
set(dir ${CMAKE_CURRENT_SOURCE_DIR})
set(ELECTROSTATICS_SOURCES
    ${dir}/boundary/electrostatics_boundary.f90
    ${dir}/boundary/electrostatics_boundary_types.f90
    ${dir}/elements/electrostatics_elements.f90
    ${dir}/elements/electrostatics_element_types.f90
    ${dir}/fields/electrostatics_fields.f90
    ${dir}/io/electrostatics_output.f90
    ${dir}/io/electrostatics_csv.f90
    ${dir}/io/electrostatics_vtu.f90
    ${dir}/io/electrostatics_gmsh.f90
    ${dir}/mesh/electrostatics_mesh.f90
    ${dir}/solver/electrostatics_static.f90
    ${dir}/electrostatics.f90
)

# Dependencies
include(FetchContent)
find_package(OpenMP REQUIRED COMPONENTS Fortran)
find_package(linalg 3.0 QUIET)
find_package(nonlin 3.1 QUIET)
find_package(diffeq 3.3 QUIET)
find_package(autodiff 1.1 QUIET)

if (NOT autodiff_FOUND)
    FetchContent_Declare(
        autodiff
        GIT_REPOSITORY "https://github.com/jchristopherson/autodiff"
        GIT_TAG main
    )
    FetchContent_MakeAvailable(autodiff)
    set(AUTODIFF_LIBRARIES autodiff)
    set(BUILD_AUTODIFF TRUE)
else()
    set(AUTODIFF_LIBRARIES autodiff::autodiff)
    set(BUILD_AUTODIFF FALSE)
endif()

if (NOT linalg_FOUND)
    message(STATUS "LINALG could not be found.  A reference version will be employed.")
    FetchContent_Declare(
        linalg
        GIT_REPOSITORY "https://github.com/jchristopherson/linalg"
    )
    FetchContent_MakeAvailable(linalg)
    set(LINALG_LIBRARIES linalg)
    set(BUILD_LINALG TRUE)
else()
    set(LINALG_LIBRARIES linalg::linalg)
    set(BUILD_LINALG FALSE)
endif()

if (NOT nonlin_FOUND)
    message(STATUS "NONLIN could not be found.  A reference version will be employed.")
    FetchContent_Declare(
        nonlin
        GIT_REPOSITORY "https://github.com/jchristopherson/nonlin"
    )
    FetchContent_MakeAvailable(nonlin)
    set(NONLIN_LIBRARIES nonlin)
    set(BUILD_NONLIN TRUE)
else()
    set(NONLIN_LIBRARIES nonlin::nonlin)
    set(BUILD_NONLIN FALSE)
endif()

if (NOT diffeq_FOUND)
    message(STATUS "DIFFEQ could not be found.  A reference version will be employed.")
    FetchContent_Declare(
        diffeq
        GIT_REPOSITORY "https://github.com/jchristopherson/diffeq"
        GIT_TAG main
    )
    FetchContent_MakeAvailable(diffeq)
    set(DIFFEQ_LIBRARIES diffeq)
    set(BUILD_DIFFEQ TRUE)
else()
    set(DIFFEQ_LIBRARIES diffeq::diffeq)
    set(BUILD_DIFFEQ FALSE)
endif()

# Build
add_library(${PROJECT_NAME} ${ELECTROSTATICS_SOURCES})
target_link_libraries(
    ${PROJECT_NAME}
    PUBLIC
    ${NONLIN_LIBRARIES}
    ${LINALG_LIBRARIES}
    ${DIFFEQ_LIBRARIES}
    ${AUTODIFF_LIBRARIES}
)
if (OpenMP_Fortran_FOUND)
    target_link_libraries(${PROJECT_NAME} PUBLIC OpenMP::OpenMP_Fortran)
    target_compile_definitions(${PROJECT_NAME} PRIVATE USEOPENMP=1)

    if (CMAKE_Fortran_COMPILER_ID MATCHES "GNU|Clang|AppleClang")
        target_compile_options(${PROJECT_NAME} PUBLIC $<$<COMPILE_LANGUAGE:Fortran>:-fopenmp>)
        target_link_options(${PROJECT_NAME} PUBLIC $<$<LINK_LANGUAGE:Fortran>:-fopenmp>)
    elseif (CMAKE_Fortran_COMPILER_ID MATCHES "Intel|IntelLLVM")
        target_compile_options(${PROJECT_NAME} PUBLIC $<$<COMPILE_LANGUAGE:Fortran>:-qopenmp>)
        target_link_options(${PROJECT_NAME} PUBLIC $<$<LINK_LANGUAGE:Fortran>:-qopenmp>)
    elseif (MSVC)
        target_compile_options(${PROJECT_NAME} PUBLIC $<$<COMPILE_LANGUAGE:Fortran>:/openmp>)
        target_link_options(${PROJECT_NAME} PUBLIC $<$<LINK_LANGUAGE:Fortran>:/openmp>)
    endif()
endif()

set_target_properties(
    ${PROJECT_NAME}
    PROPERTIES
    POSITION_INDEPENDENT_CODE ON
    WINDOWS_EXPORT_ALL_SYMBOLS ON
)

set(ELECTROSTATICS_MOD_DIR ${CMAKE_CURRENT_BINARY_DIR}/mod_files/)
if (NOT EXISTS "${ELECTROSTATICS_MOD_DIR}")
    file(MAKE_DIRECTORY "${ELECTROSTATICS_MOD_DIR}")
endif()

set_target_properties(
    ${PROJECT_NAME} PROPERTIES
    Fortran_MODULE_DIRECTORY ${ELECTROSTATICS_MOD_DIR}
)
target_include_directories(
    ${PROJECT_NAME} PUBLIC
    $<BUILD_INTERFACE:${ELECTROSTATICS_MOD_DIR}>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_MODULEDIR}>
)

# Install
install(
    TARGETS ${PROJECT_NAME}
    EXPORT ${PROJECT_NAME}-targets
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
)
install(DIRECTORY ${ELECTROSTATICS_MOD_DIR} DESTINATION ${CMAKE_INSTALL_MODULEDIR})

if (${BUILD_SHARED_LIBS})
    if (${BUILD_AUTODIFF})
        install(TARGETS ${AUTODIFF_LIBRARIES}
            RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
            LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        )
    endif()
    if (${BUILD_LINALG})
        install(TARGETS ${LINALG_LIBRARIES}
            RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
            LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        )
    endif()
    if (${BUILD_DIFFEQ})
        install(TARGETS ${DIFFEQ_LIBRARIES}
            RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
            LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        )
    endif()
    if (${BUILD_NONLIN})
        install(TARGETS ${NONLIN_LIBRARIES}
            RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
            LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        )
    endif()
else()
    if (${BUILD_AUTODIFF})
        install(TARGETS ${AUTODIFF_LIBRARIES}
            RUNTIME DESTINATION ${CMAKE_INSTALL_LIBDIR}
            LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        )
    endif()
    if (${BUILD_LINALG})
        install(TARGETS ${LINALG_LIBRARIES}
            RUNTIME DESTINATION ${CMAKE_INSTALL_LIBDIR}
            LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        )
    endif()
    if (${BUILD_DIFFEQ})
        install(TARGETS ${DIFFEQ_LIBRARIES}
            RUNTIME DESTINATION ${CMAKE_INSTALL_LIBDIR}
            LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        )
    endif()
    if (${BUILD_NONLIN})
        install(TARGETS ${NONLIN_LIBRARIES}
            RUNTIME DESTINATION ${CMAKE_INSTALL_LIBDIR}
            LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        )
    endif()
endif()