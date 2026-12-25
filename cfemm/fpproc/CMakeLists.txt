add_library(fpproc STATIC
    fpproc.cpp
    makemask.cpp
    CMPointVals.cpp
    CPostProcMElement.cpp
    MagneticSolutionSnapshot.cpp
    InMemorySolution.cpp
    NativeMachineOutputs.cpp
    )
target_include_directories(fpproc PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}> $<INSTALL_INTERFACE:include>)
target_link_libraries(fpproc PUBLIC femm fsolver)

add_executable(fpproc-test
    main.cpp
    )

target_link_libraries(fpproc-test fpproc)

add_executable(fpproc-snapshot-test test/snapshot_parity_test.cpp)
target_link_libraries(fpproc-snapshot-test PRIVATE fpproc)
add_test(NAME fpproc_snapshot_parity
    COMMAND fpproc-snapshot-test ${CMAKE_BINARY_DIR}/fsolver/test/Temp.ans)
set_tests_properties(fpproc_snapshot_parity PROPERTIES LABELS "magnetics;postprocessor;unit")
set_tests_properties(fpproc_snapshot_parity PROPERTIES DEPENDS fsolver_Temp.solve)

add_test(NAME fpproc_snapshot_age_parity
    COMMAND fpproc-snapshot-test
            ${CMAKE_BINARY_DIR}/femmcli/test/femmcli_antiperiodicBC_AGE_TorqueBenchmark.result.ans)
set_tests_properties(fpproc_snapshot_age_parity PROPERTIES
    DEPENDS femmcli_antiperiodicBC_AGE_TorqueBenchmark.lua
    LABELS "magnetics;postprocessor;unit;airgap")
install(
    TARGETS fpproc-test
    RUNTIME DESTINATION bin
    COMPONENT "cli (debug)"
    CONFIGURATIONS "Debug")
# vi:expandtab:tabstop=4 shiftwidth=4:

add_executable(a3_2_mesher_differential_test
    test/a3_2_mesher_differential_test.cpp)
target_link_libraries(a3_2_mesher_differential_test PRIVATE fpproc)
add_test(NAME a3_2_mesher_differential
    COMMAND a3_2_mesher_differential_test
        ${CMAKE_CURRENT_SOURCE_DIR}/test/fixtures/a3_2_nonperiodic.fem
        ${CMAKE_CURRENT_SOURCE_DIR}/test/fixtures/a3_2_periodic.fem
        ${CMAKE_CURRENT_SOURCE_DIR}/test/fixtures/a3_2_antiperiodic.fem)
set_tests_properties(a3_2_mesher_differential PROPERTIES
    LABELS "magnetics;mesher;solver;postprocessor;Triangle;Tangle;differential;regression"
    TIMEOUT 120)

add_executable(a3_3_age_differential_test
    test/a3_3_age_differential_test.cpp)
target_link_libraries(a3_3_age_differential_test PRIVATE fpproc)
add_test(NAME a3_3_age_differential
    COMMAND a3_3_age_differential_test
        ${CMAKE_CURRENT_SOURCE_DIR}/../femmcli/test/femmcli_antiperiodicBC_AGE_TorqueBenchmark.fem
        ${CMAKE_CURRENT_SOURCE_DIR}/test/fixtures/a3_2_periodic.fem)
set_tests_properties(a3_3_age_differential PROPERTIES
    LABELS "magnetics;airgap;mesher;solver;postprocessor;Triangle;Tangle;differential;regression"
    TIMEOUT 120)

add_executable(inmemory_circuit_test test/inmemory_circuit_test.cpp)
target_link_libraries(inmemory_circuit_test PRIVATE fpproc)
add_test(NAME fpproc_inmemory_circuit COMMAND inmemory_circuit_test)
set_tests_properties(fpproc_inmemory_circuit PROPERTIES
    LABELS "magnetics;postprocessor;unit")

add_executable(parallel_linkage_test test/parallel_linkage_test.cpp)
target_link_libraries(parallel_linkage_test PRIVATE fpproc)
add_test(NAME fpproc_parallel_linkage COMMAND parallel_linkage_test)
set_tests_properties(fpproc_parallel_linkage PROPERTIES
    LABELS "magnetics;postprocessor;unit;regression")

add_executable(d_instanced_ring_test test/d_instanced_ring_test.cpp)
target_link_libraries(d_instanced_ring_test PRIVATE fpproc Tangle::tangle)
add_test(NAME d_instanced_ring
    COMMAND d_instanced_ring_test
        ${CMAKE_CURRENT_SOURCE_DIR}/test/fixtures/d_ring_tile.fem
        ${CMAKE_CURRENT_SOURCE_DIR}/test/fixtures/d_ring_control.fem
        8)
set_tests_properties(d_instanced_ring PROPERTIES
    LABELS "magnetics;instanced;mesher;solver;postprocessor;Tangle;differential")

add_executable(inmemory_previous_test test/inmemory_previous_test.cpp)
target_link_libraries(inmemory_previous_test PRIVATE fpproc)
add_test(NAME fpproc_previous_mesh
    COMMAND inmemory_previous_test ${CMAKE_CURRENT_SOURCE_DIR}/test/fixtures/previous_dc.ans 0)
add_test(NAME fpproc_incremental_permeability
    COMMAND inmemory_previous_test ${CMAKE_CURRENT_SOURCE_DIR}/test/fixtures/previous_dc.ans 1)
set_tests_properties(fpproc_previous_mesh fpproc_incremental_permeability PROPERTIES
    LABELS "magnetics;postprocessor;regression")

add_executable(previous_solution_test test/previous_solution_test.cpp)
target_link_libraries(previous_solution_test PRIVATE fpproc)
foreach(geometry planar axi)
    foreach(mode 0 1 2)
        add_test(NAME fpproc_previous_${geometry}_${mode}
            COMMAND previous_solution_test ${geometry} ${mode})
        set_tests_properties(fpproc_previous_${geometry}_${mode} PROPERTIES
            LABELS "magnetics;solver;postprocessor;regression" TIMEOUT 30)
    endforeach()
endforeach()
add_test(NAME fpproc_previous_harmonic_1 COMMAND previous_solution_test harmonic 1)
add_test(NAME fpproc_previous_harmonic_2 COMMAND previous_solution_test harmonic 2)
add_test(NAME fpproc_previous_invalid COMMAND previous_solution_test invalid 0)
set_tests_properties(fpproc_previous_harmonic_1 fpproc_previous_harmonic_2 fpproc_previous_invalid
    PROPERTIES LABELS "magnetics;postprocessor;regression")
