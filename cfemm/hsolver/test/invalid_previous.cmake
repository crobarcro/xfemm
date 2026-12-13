# Isolate the missing/invalid inputs from the parallel Temp0/Temp1 fixtures.
set(dir "${CMAKE_CURRENT_BINARY_DIR}/previous_${CASE}")
file(MAKE_DIRECTORY "${dir}")
file(REMOVE "${dir}/Temp0.anh" "${dir}/Temp1.anh")
configure_file("${CMAKE_CURRENT_LIST_DIR}/Temp1.feh" "${dir}/Temp1.feh" COPYONLY)
execute_process(COMMAND "${MESHER}" Temp1.feh WORKING_DIRECTORY "${dir}"
    RESULT_VARIABLE status)
if(NOT status STREQUAL "0")
    message(FATAL_ERROR "Could not mesh the transient test problem")
endif()

file(STRINGS "${dir}/Temp1.node" header LIMIT_COUNT 1)
string(REGEX MATCH "[0-9]+" nodes "${header}")
if(CASE STREQUAL "wrong_count")
    file(WRITE "${dir}/Temp0.anh" "[Solution]\n0\n")
elseif(CASE STREQUAL "truncated")
    file(WRITE "${dir}/Temp0.anh" "[Solution]\n${nodes}\n0 0 300\n")
elseif(CASE STREQUAL "malformed")
    file(WRITE "${dir}/Temp0.anh" "[Solution]\n${nodes}\n0 0 invalid\n")
endif()

execute_process(COMMAND "${SOLVER}" Temp1 WORKING_DIRECTORY "${dir}"
    RESULT_VARIABLE status OUTPUT_VARIABLE output ERROR_VARIABLE errors)
if(NOT status STREQUAL "2" OR NOT output MATCHES "previous heat-flow solution"
        OR EXISTS "${dir}/Temp1.anh")
    message(FATAL_ERROR "Expected clean rejection of ${CASE} input, got ${status}: ${output} ${errors}")
endif()
