add_executable(mems_parallel_plate mems_parallel_plate.f90)
target_link_libraries(mems_parallel_plate PRIVATE electrostatics)
if(WIN32 AND BUILD_SHARED_LIBS)
    add_custom_command(TARGET mems_parallel_plate POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
            $<TARGET_RUNTIME_DLLS:mems_parallel_plate>
            $<TARGET_FILE_DIR:mems_parallel_plate>
        COMMAND_EXPAND_LISTS)
endif()

add_executable(comb_drive_example complete/comb_drive_example.f90)
target_link_libraries(comb_drive_example PRIVATE electrostatics)
if(WIN32 AND BUILD_SHARED_LIBS)
    add_custom_command(TARGET comb_drive_example POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
            $<TARGET_RUNTIME_DLLS:comb_drive_example>
            $<TARGET_FILE_DIR:comb_drive_example>
        COMMAND_EXPAND_LISTS)
endif()

if(BUILD_TESTING)
    add_executable(electrostatics_mems_geometry_tests
        ../test/mems_geometry/electrostatics_mems_geometry_tests.f90)
    add_dependencies(mems_parallel_plate electrostatics_mems_geometry_tests)
    set(example_test_dir "${CMAKE_CURRENT_BINARY_DIR}/mems_parallel_plate_test")
    file(MAKE_DIRECTORY "${example_test_dir}")
    add_test(NAME mems_parallel_plate_example
        COMMAND ${CMAKE_COMMAND}
            "-DPROGRAM=$<TARGET_FILE:mems_parallel_plate>"
            "-DVALIDATOR=$<TARGET_FILE:electrostatics_mems_geometry_tests>"
            "-DWORKDIR=${example_test_dir}"
            -P "${CMAKE_CURRENT_SOURCE_DIR}/check_mems_example.cmake")
    set_tests_properties(mems_parallel_plate_example PROPERTIES
        ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1")
endif()