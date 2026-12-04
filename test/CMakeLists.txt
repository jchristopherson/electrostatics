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