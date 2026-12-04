execute_process(
    COMMAND "${PROGRAM}" "${CASE}"
    RESULT_VARIABLE result
    OUTPUT_VARIABLE output
    ERROR_VARIABLE error_output
)
if(result STREQUAL "0")
    message(FATAL_ERROR "${CASE} unexpectedly succeeded")
endif()
string(FIND "${output}${error_output}" "${EXPECTED}" found)
if(found EQUAL -1)
    message(FATAL_ERROR
        "${CASE} failed without '${EXPECTED}': ${output}${error_output}")
endif()
