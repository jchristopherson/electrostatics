set(output_file "${WORKDIR}/mems_parallel_plate.vtu")
set(csv_file "${WORKDIR}/mems_parallel_plate.csv")
if(EXISTS "${output_file}" OR EXISTS "${csv_file}")
    message(FATAL_ERROR "Refusing to overwrite ${output_file}")
endif()
execute_process(
    COMMAND "${PROGRAM}"
    WORKING_DIRECTORY "${WORKDIR}"
    RESULT_VARIABLE result
    OUTPUT_VARIABLE output
    ERROR_VARIABLE error_output
)
if(NOT result STREQUAL "0")
    message(FATAL_ERROR "Example failed: ${output}${error_output}")
endif()

# The gap is much smaller than the plate length, so the 2D result should be
# close to, but capacitively larger than, the ideal parallel-plate solution.
string(REGEX MATCH "Capacitance: *([-+0-9.Ee]+) pF" found "${output}")
if(NOT found)
    message(FATAL_ERROR "Missing capacitance: ${output}")
endif()
set(capacitance "${CMAKE_MATCH_1}")
if(capacitance LESS 0.08855 OR capacitance GREATER 0.09000)
    message(FATAL_ERROR "Unexpected capacitance: ${capacitance} pF")
endif()
string(REGEX MATCH "Attractive force: *([-+0-9.Ee]+) uN downward" found
    "${output}")
if(NOT found)
    message(FATAL_ERROR "Missing force: ${output}")
endif()
set(force "${CMAKE_MATCH_1}")
if(force LESS 990 OR force GREATER 1005)
    message(FATAL_ERROR "Unexpected attractive force: ${force} uN")
endif()
string(REGEX MATCH "Relative charge imbalance: *([-+0-9.Ee]+)" found
    "${output}")
if(NOT found)
    message(FATAL_ERROR "Missing charge balance: ${output}")
endif()
if(CMAKE_MATCH_1 GREATER 1e-5)
    message(FATAL_ERROR "Charge is not conserved: ${CMAKE_MATCH_1}")
endif()
if(NOT EXISTS "${output_file}")
    message(FATAL_ERROR "Example did not produce a VTU file")
endif()
if(NOT EXISTS "${csv_file}")
    message(FATAL_ERROR "Example did not produce a CSV file")
endif()
file(STRINGS "${csv_file}" csv_header LIMIT_COUNT 1)
if(NOT csv_header STREQUAL "node,x_m,y_m,potential_V,Ex_V_per_m,Ey_V_per_m")
    message(FATAL_ERROR "Unexpected CSV header: ${csv_header}")
endif()
file(READ "${output_file}" vtu)
if(NOT vtu MATCHES "NumberOfPoints=\"9455\" NumberOfCells=\"9024\"" OR
   NOT vtu MATCHES "Name=\"potential\"" OR
   NOT vtu MATCHES "Name=\"electric_field\"" OR
   NOT vtu MATCHES "</VTKFile>")
    message(FATAL_ERROR "Example output is not the expected complete VTU file")
endif()
execute_process(
    COMMAND "${VALIDATOR}" "${output_file}"
    RESULT_VARIABLE geometry_result
    OUTPUT_VARIABLE geometry_output
    ERROR_VARIABLE geometry_error
)
if(NOT geometry_result STREQUAL "0")
    message(FATAL_ERROR
        "Invalid example geometry: ${geometry_output}${geometry_error}")
endif()
file(REMOVE "${output_file}" "${csv_file}")
