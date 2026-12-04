add_executable(electrostatics_static_tests electrostatics_static_tests.f90)
target_link_libraries(electrostatics_static_tests PRIVATE electrostatics)
if(WIN32 AND BUILD_SHARED_LIBS)
    add_custom_command(TARGET electrostatics_static_tests POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
            $<TARGET_RUNTIME_DLLS:electrostatics_static_tests>
            $<TARGET_FILE_DIR:electrostatics_static_tests>
        COMMAND_EXPAND_LISTS)
endif()
add_test(NAME electrostatics_static COMMAND electrostatics_static_tests)
add_executable(electrostatics_vtu_tests vtu/electrostatics_vtu_tests.f90)
target_link_libraries(electrostatics_vtu_tests PRIVATE electrostatics)
if(WIN32 AND BUILD_SHARED_LIBS)
    add_custom_command(TARGET electrostatics_vtu_tests POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
            $<TARGET_RUNTIME_DLLS:electrostatics_vtu_tests>
            $<TARGET_FILE_DIR:electrostatics_vtu_tests>
        COMMAND_EXPAND_LISTS)
endif()
add_test(NAME electrostatics_vtu COMMAND electrostatics_vtu_tests)
function(add_error_test case expected)
    add_test(NAME electrostatics_${case}
        COMMAND ${CMAKE_COMMAND}
            "-DPROGRAM=$<TARGET_FILE:electrostatics_static_tests>"
            "-DCASE=${case}"
            "-DEXPECTED=${expected}"
            -P "${CMAKE_CURRENT_SOURCE_DIR}/check_error.cmake")
endfunction()
add_error_test(inverted "inverted or singular element")
add_error_test(bad-permittivity "invalid permittivity")
add_error_test(unanchored "unanchored mesh component")
add_error_test(conflicting-potential "conflicting boundary potentials")
add_error_test(bad-boundary-node "invalid boundary node")
add_error_test(singular-boundary "singular boundary edge")
add_error_test(bad-boundary-load "invalid boundary load dimensions")
add_error_test(isolated-field-node "field node has no element")
function(add_vtu_error_test case expected)
    add_test(NAME electrostatics_vtu_${case}
        COMMAND ${CMAKE_COMMAND}
            "-DPROGRAM=$<TARGET_FILE:electrostatics_vtu_tests>"
            "-DCASE=${case}"
            "-DEXPECTED=${expected}"
            -P "${CMAKE_CURRENT_SOURCE_DIR}/check_error.cmake")
endfunction()
add_vtu_error_test(connectivity "invalid VTU connectivity")
add_vtu_error_test(dimensions "invalid VTU potential dimensions")
add_vtu_error_test(nonfinite "invalid VTU potential")
add_vtu_error_test(element "unsupported VTU element")
add_vtu_error_test(coordinates "invalid VTU coordinate dimensions")
add_vtu_error_test(empty "empty VTU mesh")
add_vtu_error_test(fielddim "invalid VTU field dimensions")
add_vtu_error_test(fieldnonfinite "invalid VTU electric field")
add_vtu_error_test(io "VTU I/O failure")