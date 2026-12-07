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
