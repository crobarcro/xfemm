if(WIN32)
    set(NEWLINE_NATIVE WIN32)
else()
    set(NEWLINE_NATIVE UNIX)
endif()
## test_fsolver(<name> <premeshed>)
# Add tests to solve <name>.fem, and to compare the output file against a stored version:
# 1. Run fmesher (if <premeshed> is false)
# 2. Run fsolver <name>
# 3. Add disabled check to compare <name>.ans against <name>.ans.check
function(test_fsolver name premeshed)
    # convert check file to native line endings:
    configure_file("${CMAKE_CURRENT_LIST_DIR}/${name}.fem" "${CMAKE_CURRENT_BINARY_DIR}/${name}.fem" @ONLY NEWLINE_STYLE ${NEWLINE_NATIVE})
    configure_file("${CMAKE_CURRENT_LIST_DIR}/${name}.ans.check" "${CMAKE_CURRENT_BINARY_DIR}/${name}.ans.check" @ONLY NEWLINE_STYLE ${NEWLINE_NATIVE})
    if(premeshed)
        # copy files at test time because the solver deletes them
        # (otherwise you would need to re-run cmake after each ctest run)
        add_test(NAME fsolver_${name}.setup
            COMMAND "${CMAKE_COMMAND}"
            -E copy
            "${CMAKE_CURRENT_LIST_DIR}/${name}.edge"
            "${CMAKE_CURRENT_LIST_DIR}/${name}.ele"
            "${CMAKE_CURRENT_LIST_DIR}/${name}.node"
            "${CMAKE_CURRENT_LIST_DIR}/${name}.pbc"
            #"${CMAKE_CURRENT_LIST_DIR}/${name}.poly"
            .
            )
    else()
        add_test(NAME fsolver_${name}.mesh
            COMMAND fmesher-bin "${name}.fem"
            )
        set_tests_properties(fsolver_${name}.mesh PROPERTIES
            LABELS "magnetics;mesher"
            )
    endif()
    add_test(NAME fsolver_${name}.solve
        COMMAND fsolver-bin "${name}"
        )
    set_tests_properties(fsolver_${name}.solve PROPERTIES
        LABELS "magnetics;solver"
        )
    if(premeshed)
        set_tests_properties(fsolver_${name}.solve PROPERTIES DEPENDS fsolver_${name}.setup)
    else()
        set_tests_properties(fsolver_${name}.solve PROPERTIES DEPENDS fsolver_${name}.mesh)
    endif()

    # DISABLED property was introduced in cmake 3.9
    # skip test alltogether in earlier versions
    if(NOT "${CMAKE_VERSION}" VERSION_LESS 3.9)
        add_test(NAME fsolver_${name}.check
            COMMAND "${CMAKE_COMMAND}"
            -E compare_files "${name}.ans" "${name}.ans.check"
            )
        set_tests_properties(fsolver_${name}.check PROPERTIES
            DEPENDS fsolver_${name}.solve
            LABELS "magnetics"
            )
        # disable hair-trigger comparison by default
        set_tests_properties(fsolver_${name}.check PROPERTIES DISABLED TRUE)
    endif()
endfunction()

test_fsolver(Temp TRUE)
test_fsolver(Temp1 FALSE)

add_executable(analysis_session_test analysis_session_test.cpp)
target_link_libraries(analysis_session_test PRIVATE fsolver)
add_test(NAME analysis_session COMMAND analysis_session_test)
set_tests_properties(analysis_session PROPERTIES LABELS "magnetics;solver;unit")

add_executable(analysis_session_instanced_test analysis_session_instanced_test.cpp)
target_link_libraries(analysis_session_instanced_test PRIVATE native_equivalence)
add_test(NAME analysis_session_instanced COMMAND analysis_session_instanced_test)
set_tests_properties(analysis_session_instanced PROPERTIES
    LABELS "magnetics;solver;instanced;unit")

add_executable(analysis_session_machine_test analysis_session_machine_test.cpp)
target_link_libraries(analysis_session_machine_test PRIVATE fpproc)
add_test(NAME analysis_session_machine COMMAND analysis_session_machine_test)
set_tests_properties(analysis_session_machine PROPERTIES
    LABELS "magnetics;solver;instanced;unit")

# Shared G5.1 test harness. No production solver dependencies on test utilities.
add_library(native_equivalence STATIC NativeEquivalence.cpp NativeMatrixFieldEquivalence.cpp NativeCircuitEnergyEquivalence.cpp NativeForceTorqueEquivalence.cpp)
target_link_libraries(native_equivalence PUBLIC fsolver fpproc)
target_include_directories(native_equivalence PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}")

add_executable(analysis_session_distortion_test analysis_session_distortion_test.cpp)
target_link_libraries(analysis_session_distortion_test PRIVATE native_equivalence)
add_test(NAME analysis_session_distortion COMMAND analysis_session_distortion_test)
set_tests_properties(analysis_session_distortion PROPERTIES
    LABELS "magnetics;solver;instanced;native;geometry;unit" TIMEOUT 90)

add_executable(native_equivalence_harness_test native_equivalence_harness_test.cpp)
target_link_libraries(native_equivalence_harness_test PRIVATE native_equivalence)
add_test(NAME native_equivalence_harness COMMAND native_equivalence_harness_test)
set_tests_properties(native_equivalence_harness PROPERTIES
    LABELS "magnetics;solver;instanced;native;unit")

# G5.5 RNFoundry-derived full-physics cross-fixture check. A 60-degree
# machine sector runs on every build; the complete 360-degree sweep can be
# invoked explicitly with --full, using the same test executable.
add_executable(eccentric_machine_test eccentric_machine_test.cpp)
target_link_libraries(eccentric_machine_test PRIVATE native_equivalence)
add_test(NAME eccentric_machine_nonlinear_motion COMMAND eccentric_machine_test --nonlinear-motion)
set_tests_properties(eccentric_machine_nonlinear_motion PROPERTIES TIMEOUT 600
    LABELS "magnetics;solver;postprocessor;instanced;AGE;N4"
    ENVIRONMENT "PETSC_OPTIONS=-pc_type gamg -ksp_rtol 1e-12 -ksp_max_it 4000;XFEMM_LEGACY_PCG_STORAGE=packed")
add_test(NAME eccentric_machine_linear_motion COMMAND eccentric_machine_test --linear-motion)
set_tests_properties(eccentric_machine_linear_motion PROPERTIES TIMEOUT 300
    LABELS "magnetics;solver;postprocessor;instanced;AGE;N3"
    ENVIRONMENT "PETSC_OPTIONS=-pc_type gamg -ksp_rtol 1e-12 -ksp_max_it 4000;XFEMM_LEGACY_PCG_STORAGE=packed")
add_test(NAME eccentric_machine_reuse COMMAND eccentric_machine_test --motion-reuse)
set_tests_properties(eccentric_machine_reuse PROPERTIES TIMEOUT 300
    LABELS "magnetics;solver;postprocessor;instanced;AGE;N2"
    ENVIRONMENT "PETSC_OPTIONS=-pc_type gamg -ksp_rtol 1e-12 -ksp_max_it 4000;XFEMM_LEGACY_PCG_STORAGE=packed")
add_test(NAME eccentric_machine COMMAND eccentric_machine_test)
set_tests_properties(eccentric_machine PROPERTIES TIMEOUT 300
    LABELS "magnetics;solver;postprocessor;instanced;AGE;K"
    ENVIRONMENT "PETSC_OPTIONS=-pc_type gamg -ksp_rtol 1e-12 -ksp_max_it 4000;XFEMM_LEGACY_PCG_STORAGE=packed")

add_executable(native_machine_g5_5_test native_machine_g5_5_test.cpp)
target_link_libraries(native_machine_g5_5_test PRIVATE native_equivalence)
add_test(NAME native_machine_g5_5
    COMMAND native_machine_g5_5_test
      "${CMAKE_CURRENT_LIST_DIR}/../../../mfemm/testing/radial_machine/data/radial_machine_tiled.json"
      "${CMAKE_CURRENT_LIST_DIR}/../../../mfemm/testing/radial_machine/data/radial_machine_sliding_g5_5.fem")
# Fail under the configured production solver, including the default PETSc
# path: no LU override, fallback, relaxed tolerance or CTest WILL_FAIL bypass.
# Independent conventional mesh and instanced machine must *both* converge.
# The original shifted-AGE PETSc failure has a separate coarse regression.
set_tests_properties(native_machine_g5_5 PROPERTIES
    TIMEOUT 300
    LABELS "magnetics;solver;postprocessor;instanced;native;AGE;RNFoundry;machine;G5.5")

set(radial_machine_fixture_root "${CMAKE_CURRENT_LIST_DIR}/../../../mfemm/testing/radial_machine")
set(radial_machine_tiled_fixture "${radial_machine_fixture_root}/data/radial_machine_tiled.json")
add_executable(analysis_session_options_test analysis_session_options_test.cpp)
target_link_libraries(analysis_session_options_test PRIVATE native_equivalence)
add_test(NAME analysis_session_options COMMAND analysis_session_options_test
    "${radial_machine_fixture_root}/../tiled_motion.json"
    "${radial_machine_fixture_root}/../tiled_ring.json" "${radial_machine_tiled_fixture}")
set_tests_properties(analysis_session_options PROPERTIES TIMEOUT 600
    LABELS "magnetics;solver;instanced;AGE;N5"
    ENVIRONMENT "PETSC_OPTIONS=-pc_type gamg -ksp_rtol 1e-12 -ksp_max_it 4000;XFEMM_LEGACY_PCG_STORAGE=packed")
add_test(NAME analysis_session_rotor_group
    COMMAND analysis_session_machine_test "${radial_machine_tiled_fixture}")
set_tests_properties(analysis_session_rotor_group PROPERTIES
    LABELS "magnetics;solver;instanced;machine;AGE" TIMEOUT 90)
add_test(NAME native_machine_g5_7_balanced
    COMMAND native_machine_g5_5_test "${radial_machine_tiled_fixture}" --excited --single)
set_tests_properties(native_machine_g5_7_balanced PROPERTIES
    TIMEOUT 300
    LABELS "magnetics;solver;postprocessor;instanced;native;AGE;RNFoundry;machine;G5.7")

# Exercise packed SSOR across nonlinear reassembly, constraints and mask
# solves. Leave the default-path test above on the configured backend.
add_test(NAME native_machine_packed_pcg
    COMMAND native_machine_g5_5_test "${radial_machine_tiled_fixture}"
        --excited --single --template-ordering --tight-precision)
set_tests_properties(native_machine_packed_pcg PROPERTIES
    ENVIRONMENT "XFEMM_SOLVER_BACKEND=legacy;XFEMM_LEGACY_PCG_STORAGE=packed"
    TIMEOUT 300 LABELS "magnetics;solver;instanced;native;machine;legacy")

if(XFEMM_USE_PETSc)
    # Compare the optimised native path to materialised CG/ILU on the
    # nonlinear loaded machine. Keep the existing default-path test above.
    add_test(NAME native_machine_template_multigrid
        COMMAND native_machine_g5_5_test "${radial_machine_tiled_fixture}"
            --excited --single --template-ordering --multigrid)
    set_tests_properties(native_machine_template_multigrid PROPERTIES
        ENVIRONMENT "XFEMM_SOLVER_BACKEND=petsc;PETSC_OPTIONS="
        TIMEOUT 300 LABELS "magnetics;solver;instanced;native;machine;petsc")
endif()

add_test(NAME native_machine_warm_start
    COMMAND native_machine_g5_5_test "${radial_machine_tiled_fixture}" --warm-start)
set_tests_properties(native_machine_warm_start PROPERTIES
    TIMEOUT 480
    LABELS "magnetics;solver;postprocessor;instanced;native;AGE;RNFoundry;machine;regression")

add_test(NAME native_recovery_sector COMMAND native_machine_g5_5_test
    "${radial_machine_tiled_fixture}" --recover-sector)
set_tests_properties(native_recovery_sector PROPERTIES TIMEOUT 300
    ENVIRONMENT "PETSC_OPTIONS=-ksp_rtol 1e-12 -ksp_max_it 4000"
    LABELS "magnetics;solver;postprocessor;instanced;native;AGE;machine;circuit")

option(XFEMM_ENABLE_EXTENDED_MACHINE_TESTS
    "Register the opt-in full-ring RNFoundry machine validation" OFF)
option(XFEMM_ENABLE_G58_AS_AUTHORED_STUDY
    "Register the unrefined independent full-ring reference as a mesh-sensitivity study" OFF)
if(XFEMM_ENABLE_EXTENDED_MACHINE_TESTS)
    if(XFEMM_USE_PETSc)
        add_test(NAME circuit_full_electrical COMMAND native_machine_g5_5_test
            "${radial_machine_tiled_fixture}" --electrical)
        add_test(NAME circuit_full_balanced COMMAND native_machine_g5_5_test
            "${radial_machine_tiled_fixture}" --excited --full --template-ordering --multigrid)
        set_tests_properties(circuit_full_electrical circuit_full_balanced PROPERTIES
            TIMEOUT 4200 RUN_SERIAL TRUE LABELS "magnetics;circuit;extended-machine"
            ENVIRONMENT "XFEMM_SOLVER_BACKEND=petsc;PETSC_OPTIONS=-ksp_rtol 1e-12 -ksp_max_it 4000 -ksp_converged_reason")
    endif()
    add_test(NAME native_machine_g5_6_full_zero_current
        COMMAND native_machine_g5_5_test
          "${radial_machine_tiled_fixture}" --qualify-full)
    set_tests_properties(native_machine_g5_6_full_zero_current PROPERTIES
        TIMEOUT 7200 RUN_SERIAL TRUE
        LABELS "magnetics;solver;instanced;native;AGE;RNFoundry;G5.6;extended-machine")
    add_test(NAME native_machine_g5_7_full_balanced
        COMMAND native_machine_g5_5_test "${radial_machine_tiled_fixture}" --excited --full)
    set_tests_properties(native_machine_g5_7_full_balanced PROPERTIES
        TIMEOUT 7200 RUN_SERIAL TRUE
        LABELS "magnetics;solver;postprocessor;instanced;native;AGE;RNFoundry;G5.7;extended-machine")
    add_test(NAME native_machine_g5_7_full_asymmetry
        COMMAND native_machine_g5_5_test "${radial_machine_tiled_fixture}" --asymmetric)
    set_tests_properties(native_machine_g5_7_full_asymmetry PROPERTIES
        TIMEOUT 7200 RUN_SERIAL TRUE
        LABELS "magnetics;solver;postprocessor;instanced;native;AGE;RNFoundry;G5.7;extended-machine")
    # Generate the qualification mesh controls from the pinned conventional
    # drawing. The setup requires Python, not RNFoundry or an expanded tile.
    find_package(Python3 REQUIRED COMPONENTS Interpreter)
    set(g58_full_drawing "${radial_machine_fixture_root}/data/radial_machine_sliding_full.fem")
    set(g58_prepared_fixture "${CMAKE_CURRENT_BINARY_DIR}/radial_machine_g58_qualification.fem")
    set(g58_stator_diameter 0.000125)
    add_test(NAME native_machine_g5_8_prepare_independent_fixture
        COMMAND "${Python3_EXECUTABLE}" "${radial_machine_fixture_root}/refine_g5_5_fixture.py"
          "${g58_full_drawing}" "${g58_prepared_fixture}" --arc-degrees 0.125 --diameter-m 0.0004
          --rotor-air-diameter-m 0.0001
          --stator-air-diameter-m "${g58_stator_diameter}")
    set_tests_properties(native_machine_g5_8_prepare_independent_fixture PROPERTIES
        FIXTURES_SETUP g58_independent_fixture
        LABELS "magnetics;RNFoundry;G5.8;extended-machine")
    add_test(NAME eccentric_machine_loads COMMAND eccentric_machine_test --loads)
    add_test(NAME native_machine_nonlinear_motion
        COMMAND native_machine_g5_5_test "${radial_machine_tiled_fixture}" --nonlinear-ring)
    set_tests_properties(native_machine_nonlinear_motion PROPERTIES
        TIMEOUT 4200 RUN_SERIAL TRUE
        ENVIRONMENT "PETSC_OPTIONS=-pc_type gamg -ksp_rtol 1e-12 -ksp_max_it 4000;XFEMM_LEGACY_PCG_STORAGE=packed"
        LABELS "magnetics;solver;postprocessor;instanced;native;AGE;N4;extended-machine")
    add_test(NAME native_machine_eccentric_ring
        COMMAND native_machine_g5_5_test "${radial_machine_tiled_fixture}" --eccentric-ring
          "${g58_prepared_fixture}")
    set_tests_properties(native_machine_eccentric_ring PROPERTIES FIXTURES_REQUIRED g58_independent_fixture)
    set_tests_properties(eccentric_machine_loads native_machine_eccentric_ring PROPERTIES
        TIMEOUT 4200 RUN_SERIAL TRUE
        ENVIRONMENT "PETSC_OPTIONS=-pc_type gamg -ksp_rtol 1e-12 -ksp_max_it 4000;XFEMM_LEGACY_PCG_STORAGE=packed"
        LABELS "magnetics;solver;postprocessor;instanced;native;AGE;K6;extended-machine")
    foreach(air panels global)
        add_test(NAME native_machine_linear_motion_${air}
            COMMAND native_machine_g5_5_test "${radial_machine_tiled_fixture}" --linear-${air}
              "${g58_prepared_fixture}")
        set_tests_properties(native_machine_linear_motion_${air} PROPERTIES
            FIXTURES_REQUIRED g58_independent_fixture TIMEOUT 4200 RUN_SERIAL TRUE
            ENVIRONMENT "PETSC_OPTIONS=-pc_type gamg -ksp_rtol 1e-12 -ksp_max_it 4000;XFEMM_LEGACY_PCG_STORAGE=packed"
            LABELS "magnetics;solver;postprocessor;instanced;native;N3;extended-machine")
        add_test(NAME native_machine_reuse_${air}
            COMMAND native_machine_g5_5_test "${radial_machine_tiled_fixture}" --reuse-${air}
              "${g58_prepared_fixture}")
        set_tests_properties(native_machine_reuse_${air} PROPERTIES
            FIXTURES_REQUIRED g58_independent_fixture TIMEOUT 4200 RUN_SERIAL TRUE
            ENVIRONMENT "PETSC_OPTIONS=-pc_type gamg -ksp_rtol 1e-12 -ksp_max_it 4000;XFEMM_LEGACY_PCG_STORAGE=packed"
            LABELS "magnetics;solver;instanced;native;N2;extended-machine")
    endforeach()
    add_test(NAME native_machine_partition_shift
        COMMAND native_machine_g5_5_test "${radial_machine_tiled_fixture}" --trace-shift
          "${g58_prepared_fixture}")
    set_tests_properties(native_machine_partition_shift PROPERTIES
        FIXTURES_REQUIRED g58_independent_fixture TIMEOUT 4200 RUN_SERIAL TRUE
        ENVIRONMENT "PETSC_OPTIONS=-pc_type gamg -ksp_rtol 1e-12 -ksp_max_it 4000;XFEMM_LEGACY_PCG_STORAGE=packed"
        LABELS "magnetics;solver;instanced;native;N1;extended-machine")
    add_test(NAME native_machine_static_offset
        COMMAND native_machine_g5_5_test "${radial_machine_tiled_fixture}" --static-offset
          "${g58_prepared_fixture}")
    set_tests_properties(native_machine_static_offset PROPERTIES
        FIXTURES_REQUIRED g58_independent_fixture TIMEOUT 7200 RUN_SERIAL TRUE
        ENVIRONMENT "PETSC_OPTIONS=-pc_type gamg -ksp_rtol 1e-12 -ksp_max_it 4000;XFEMM_LEGACY_PCG_STORAGE=packed"
        LABELS "magnetics;solver;postprocessor;instanced;native;J7;extended-machine")
    add_test(NAME native_machine_g5_8_independent_full
        COMMAND native_machine_g5_5_test "${radial_machine_tiled_fixture}" --independent-full
          "${g58_prepared_fixture}" 0.125 0.0004 --keep-tiled-min-angle
          --stator-air-diameter-m "${g58_stator_diameter}")
    set_tests_properties(native_machine_g5_8_independent_full PROPERTIES
        FIXTURES_REQUIRED g58_independent_fixture TIMEOUT 7200 RUN_SERIAL TRUE
        LABELS "magnetics;solver;postprocessor;instanced;native;AGE;RNFoundry;G5.8;extended-machine")
    # Separate linear controls. Keep the nonlinear qualification above intact.
    add_test(NAME native_recovery_independent
        COMMAND native_machine_g5_5_test "${radial_machine_tiled_fixture}" --recover-independent
          "${g58_prepared_fixture}" 0.125 0.0004 --keep-tiled-min-angle
          --stator-air-diameter-m "${g58_stator_diameter}")
    set_tests_properties(native_recovery_independent PROPERTIES FIXTURES_REQUIRED g58_independent_fixture)
    foreach(drive electrical balanced)
        add_test(NAME native_recovery_${drive}
            COMMAND native_machine_g5_5_test "${radial_machine_tiled_fixture}" --recover-${drive})
    endforeach()
    set_tests_properties(native_recovery_independent native_recovery_electrical native_recovery_balanced
        PROPERTIES TIMEOUT 4200 RUN_SERIAL TRUE
        ENVIRONMENT "XFEMM_SOLVER_BACKEND=legacy;XFEMM_LEGACY_PCG_STORAGE=packed"
        LABELS "magnetics;solver;postprocessor;instanced;native;AGE;circuit;L6;extended-machine")
    if(XFEMM_ENABLE_G58_AS_AUTHORED_STUDY)
        add_test(NAME native_machine_g5_8_independent_as_authored
            COMMAND native_machine_g5_5_test "${radial_machine_tiled_fixture}" --independent-full
              "${g58_full_drawing}")
        set_tests_properties(native_machine_g5_8_independent_as_authored PROPERTIES
            TIMEOUT 7200 RUN_SERIAL TRUE
            LABELS "magnetics;solver;postprocessor;instanced;native;AGE;RNFoundry;G5.8;g58-mesh-study")
    endif()
    set(XFEMM_G58_REFINED_FIXTURE "" CACHE FILEPATH
        "Optional independent full-ring mesh-control input refined to 0.25 degrees and 0.75 mm")
    if(XFEMM_G58_REFINED_FIXTURE)
        add_test(NAME native_machine_g5_8_independent_refined
            COMMAND native_machine_g5_5_test "${radial_machine_tiled_fixture}" --independent-full
              "${XFEMM_G58_REFINED_FIXTURE}" 0.25 0.00075)
        set_tests_properties(native_machine_g5_8_independent_refined PROPERTIES
            TIMEOUT 7200 RUN_SERIAL TRUE
            LABELS "magnetics;solver;postprocessor;instanced;native;AGE;RNFoundry;G5.8;g58-mesh-study")
    endif()
    set(XFEMM_G58_FINE_FIXTURE "" CACHE FILEPATH
        "Optional 0.125-degree/0.4-mm conventional input for the G5.8 fine controls")
    set(XFEMM_G58_STATOR_AIR_DIAMETER "" CACHE STRING
        "Optional matched stator-air diameter cap in metres for the G5.8 fine full-ring control")
    if(XFEMM_G58_FINE_FIXTURE)
        add_test(NAME native_machine_g5_8_independent_fine_cogging
            COMMAND native_machine_g5_5_test "${radial_machine_tiled_fixture}" --independent-full
              "${XFEMM_G58_FINE_FIXTURE}" 0.125 0.0004 --cogging-only)
        set_tests_properties(native_machine_g5_8_independent_fine_cogging PROPERTIES
            TIMEOUT 7200 RUN_SERIAL TRUE
            LABELS "magnetics;solver;postprocessor;instanced;native;AGE;RNFoundry;G5.8;g58-mesh-study")
        add_test(NAME native_machine_g5_8_independent_quality_control
            COMMAND native_machine_g5_5_test "${radial_machine_tiled_fixture}" --independent-full
              "${XFEMM_G58_FINE_FIXTURE}" 0.125 0.0004 --cogging-only --keep-tiled-min-angle)
        set_tests_properties(native_machine_g5_8_independent_quality_control PROPERTIES
            TIMEOUT 7200 RUN_SERIAL TRUE
            LABELS "magnetics;solver;postprocessor;instanced;native;AGE;RNFoundry;G5.8;g58-mesh-study")
        set(g58_fine_full_args --keep-tiled-min-angle)
        if(XFEMM_G58_STATOR_AIR_DIAMETER)
            list(APPEND g58_fine_full_args --stator-air-diameter-m "${XFEMM_G58_STATOR_AIR_DIAMETER}")
        endif()
        add_test(NAME native_machine_g5_8_independent_fine_full
            COMMAND native_machine_g5_5_test "${radial_machine_tiled_fixture}" --independent-full
              "${XFEMM_G58_FINE_FIXTURE}" 0.125 0.0004 ${g58_fine_full_args})
        set_tests_properties(native_machine_g5_8_independent_fine_full PROPERTIES
            TIMEOUT 7200 RUN_SERIAL TRUE
            LABELS "magnetics;solver;postprocessor;instanced;native;AGE;RNFoundry;G5.8;g58-mesh-study")
    endif()
endif()

# The original issue #81 mesh is intentionally NOT refined. Keep it separate
# from cross-mesh torque acceptance and exercise both a reused session and
# a cold shifted-angle session under the selected backend (including PETSc).
foreach(mode IN ITEMS sweep cold)
    set(coarse_args)
    if(mode STREQUAL "cold")
        set(coarse_args --single)
    endif()
    add_test(NAME native_machine_issue81_coarse_${mode}
        COMMAND native_machine_g5_5_test
          "${CMAKE_CURRENT_LIST_DIR}/../../../mfemm/testing/radial_machine/data/radial_machine_tiled_issue81_coarse.json"
          --coarse-reproducer ${coarse_args})
    set_tests_properties(native_machine_issue81_coarse_${mode} PROPERTIES
        TIMEOUT 300
        LABELS "magnetics;solver;instanced;native;AGE;RNFoundry;issue81")
endforeach()

# Run each solver independently so a failure in one path or in a physical
# comparator cannot hide the convergence status of the other path.
foreach(path IN ITEMS materialized native)
    add_test(NAME native_machine_issue81_coarse_${path}_convergence
        COMMAND native_machine_g5_5_test
          "${CMAKE_CURRENT_LIST_DIR}/../../../mfemm/testing/radial_machine/data/radial_machine_tiled_issue81_coarse.json"
          --coarse-reproducer --${path}-only)
    set_tests_properties(native_machine_issue81_coarse_${path}_convergence PROPERTIES
        TIMEOUT 300
        LABELS "magnetics;solver;instanced;native;AGE;RNFoundry;issue81")
endforeach()

add_executable(native_force_torque_equivalence_test native_force_torque_equivalence_test.cpp)
target_link_libraries(native_force_torque_equivalence_test PRIVATE native_equivalence)
add_test(NAME native_force_torque_equivalence
    COMMAND native_force_torque_equivalence_test
            "${CMAKE_CURRENT_LIST_DIR}/../../femmcli/test/femmcli_antiperiodicBC_AGE_TorqueBenchmark.fem")
set_tests_properties(native_force_torque_equivalence PROPERTIES
    LABELS "magnetics;solver;postprocessor;instanced;native;AGE;unit")

add_executable(native_circuit_energy_equivalence_test native_circuit_energy_equivalence_test.cpp)
target_link_libraries(native_circuit_energy_equivalence_test PRIVATE native_equivalence)
add_test(NAME native_circuit_energy_equivalence COMMAND native_circuit_energy_equivalence_test)
set_tests_properties(native_circuit_energy_equivalence PROPERTIES
    LABELS "magnetics;solver;postprocessor;instanced;native;unit")

add_test(NAME native_circuit_rejected_step
    COMMAND native_circuit_energy_equivalence_test --rejected-step)
set_tests_properties(native_circuit_rejected_step PROPERTIES
    LABELS "magnetics;solver;postprocessor;instanced;native;regression")

add_executable(native_matrix_field_equivalence_test native_matrix_field_equivalence_test.cpp)
target_link_libraries(native_matrix_field_equivalence_test PRIVATE native_equivalence)
add_test(NAME native_matrix_field_equivalence COMMAND native_matrix_field_equivalence_test)
set_tests_properties(native_matrix_field_equivalence PROPERTIES
    LABELS "magnetics;solver;instanced;native;unit")

add_executable(tiled_model_airgap_test tiled_model_airgap_test.cpp)
target_link_libraries(tiled_model_airgap_test PRIVATE native_equivalence)
add_test(NAME native_h3_template_cache COMMAND tiled_model_airgap_test --template-cache)
set_tests_properties(native_h3_template_cache PROPERTIES
    LABELS "magnetics;solver;instanced;native;H3" TIMEOUT 120)
add_test(NAME tiled_model_airgap COMMAND tiled_model_airgap_test)
set_tests_properties(tiled_model_airgap PROPERTIES
    LABELS "solver;Tangle;tiled;instanced;unit")

add_test(NAME native_machine_g5_7_compact_asymmetry COMMAND tiled_model_airgap_test --asymmetry)
set_tests_properties(native_machine_g5_7_compact_asymmetry
    PROPERTIES TIMEOUT 120 LABELS "magnetics;solver;instanced;native;AGE;G5.7")

add_test(NAME native_age_relative_angles COMMAND tiled_model_airgap_test --relative-angles)
set_tests_properties(native_age_relative_angles
    PROPERTIES TIMEOUT 300 LABELS "magnetics;solver;instanced;native;AGE;R1")

if(XFEMM_USE_PETSc)
    add_test(NAME native_petsc_age_preallocation COMMAND tiled_model_airgap_test --petsc-allocation)
    set_tests_properties(native_petsc_age_preallocation PROPERTIES
        ENVIRONMENT "XFEMM_SOLVER_BACKEND=petsc;PETSC_OPTIONS="
        TIMEOUT 300 LABELS "magnetics;solver;instanced;native;AGE;petsc")
endif()

add_executable(native_retained_system_test native_retained_system_test.cpp)
target_link_libraries(native_retained_system_test PRIVATE fsolver)
add_test(NAME native_retained_system COMMAND native_retained_system_test)
set_tests_properties(native_retained_system PROPERTIES LABELS "magnetics;solver;instanced")

add_executable(native_local_schur_test native_local_schur_test.cpp)
target_link_libraries(native_local_schur_test PRIVATE fsolver)
add_test(NAME native_local_schur COMMAND native_local_schur_test)
set_tests_properties(native_local_schur PROPERTIES LABELS "magnetics;solver;instanced")

add_executable(native_static2d_test native_static2d_test.cpp)
target_link_libraries(native_static2d_test PRIVATE native_equivalence)
add_test(NAME native_static2d COMMAND native_static2d_test)
set_tests_properties(native_static2d PROPERTIES
    LABELS "magnetics;solver;instanced;native;unit")

add_executable(instanced_solver_benchmark instanced_solver_benchmark.cpp)
target_link_libraries(instanced_solver_benchmark PRIVATE native_equivalence)
add_test(NAME instanced_benchmark_native_path
    COMMAND instanced_solver_benchmark --method native --instance-divisor 36 --repeats 2
        --tiled "${CMAKE_CURRENT_LIST_DIR}/../../../mfemm/testing/tiled_ring.json")
set_tests_properties(instanced_benchmark_native_path PROPERTIES
    LABELS "magnetics;solver;instanced;native;benchmark" TIMEOUT 30)

add_test(NAME native_h1_stiffness_cache_benchmark
    COMMAND instanced_solver_benchmark --method native --instance-divisor 6 --repeats 2
        --stiffness-cache on --tiled "${CMAKE_CURRENT_LIST_DIR}/../../../mfemm/testing/tiled_ring.json")
set_tests_properties(native_h1_stiffness_cache_benchmark PROPERTIES
    PASS_REGULAR_EXPRESSION "cache=on .*entries=[1-9][0-9]* reuses=[1-9]"
    FAIL_REGULAR_EXPRESSION "benchmark failed"
    LABELS "magnetics;solver;instanced;native;benchmark;H1" TIMEOUT 30)

add_executable(periodic_pbc_without_age_test periodic_pbc_without_age_test.cpp)
target_link_libraries(periodic_pbc_without_age_test PRIVATE fsolver)
add_test(NAME periodic_pbc_without_age
    COMMAND periodic_pbc_without_age_test "${CMAKE_CURRENT_LIST_DIR}/Temp")
set_tests_properties(periodic_pbc_without_age PROPERTIES
    LABELS "magnetics;solver;unit;periodic")

add_test(NAME instanced_partition_export
    COMMAND instanced_solver_benchmark --method native --instance-divisor 6
        --tiled "${radial_machine_tiled_fixture}"
        --partition-input "${CMAKE_CURRENT_BINARY_DIR}/partition-sector.txt")
set_tests_properties(instanced_partition_export PROPERTIES
    LABELS "magnetics;solver;instanced;benchmark" TIMEOUT 60)

add_test(NAME instanced_linear_scatter
    COMMAND instanced_solver_benchmark --method native --template-ordering --instance-divisor 6
        --tiled "${radial_machine_tiled_fixture}" --stiffness-cache on --batch-volume
        --linear-experiment "${CMAKE_CURRENT_BINARY_DIR}/scatter-sector" --verify-schur)
set_tests_properties(instanced_linear_scatter PROPERTIES
    LABELS "magnetics;solver;instanced;native;AGE;machine" TIMEOUT 300
    FAIL_REGULAR_EXPRESSION "benchmark failed"
    PASS_REGULAR_EXPRESSION "schur_check nodes=40694 current_A=1.25 inner_deg=5.25 partition=tiles")

add_test(NAME instanced_linear_retained
    COMMAND instanced_solver_benchmark --method native --template-ordering --instance-divisor 6
        --tiled "${radial_machine_tiled_fixture}" --stiffness-cache on --batch-volume
        --linear-experiment "${CMAKE_CURRENT_BINARY_DIR}/retained-sector" --verify-retained --tight-precision)
set_tests_properties(instanced_linear_retained PROPERTIES
    ENVIRONMENT "PETSC_OPTIONS=-ksp_rtol 1e-12 -ksp_max_it 4000"
    LABELS "magnetics;solver;instanced;native;AGE;machine" TIMEOUT 300
    FAIL_REGULAR_EXPRESSION "benchmark failed"
    PASS_REGULAR_EXPRESSION "retained_check nodes=40694 drive=moved current_A=1.25 inner_deg=5.25 partition=tiles")

foreach(policy keep refactor)
    add_test(NAME instanced_linear_recovery_${policy}
        COMMAND instanced_solver_benchmark --method native --template-ordering --instance-divisor 6
            --tiled "${radial_machine_tiled_fixture}" --stiffness-cache on --batch-volume
            --linear-experiment "${CMAKE_CURRENT_BINARY_DIR}/recovery-${policy}"
            --verify-recovery ${policy} --tight-precision)
    set_tests_properties(instanced_linear_recovery_${policy} PROPERTIES
        ENVIRONMENT "PETSC_OPTIONS=-ksp_rtol 1e-12 -ksp_max_it 4000"
        LABELS "magnetics;solver;instanced;native;AGE;machine" TIMEOUT 300
        FAIL_REGULAR_EXPRESSION "benchmark failed"
        PASS_REGULAR_EXPRESSION "recovery_check nodes=40694 policy=${policy} drive=moved partition=tiles")
endforeach()

# Paired L6/L7 comparisons share the same mesh and alternate solve order.
foreach(sweep loads positions)
    if(sweep STREQUAL "loads")
        set(plan tiles)
    else()
        set(plan triples)
    endif()
    add_test(NAME instanced_linear_reuse_${sweep}
        COMMAND instanced_solver_benchmark --method native --template-ordering --instance-divisor 6
            --tiled "${radial_machine_tiled_fixture}" --stiffness-cache on --batch-volume
            --reuse-sweep ${sweep} ${plan})
    set_tests_properties(instanced_linear_reuse_${sweep} PROPERTIES
        ENVIRONMENT "PETSC_OPTIONS=-ksp_rtol 1e-12 -ksp_max_it 4000"
        LABELS "magnetics;solver;instanced;native;AGE;machine;L7" TIMEOUT 480)
    add_test(NAME instanced_linear_implicit_${sweep}
        COMMAND instanced_solver_benchmark --method native --template-ordering --instance-divisor 6
            --tiled "${radial_machine_tiled_fixture}" --stiffness-cache on --batch-volume
            --implicit-sweep ${sweep} ${plan})
    set_tests_properties(instanced_linear_implicit_${sweep} PROPERTIES
        ENVIRONMENT "PETSC_OPTIONS=-ksp_rtol 1e-12 -ksp_max_it 4000"
        LABELS "magnetics;solver;instanced;native;AGE;machine;L8" TIMEOUT 480)
    if(XFEMM_ENABLE_EXTENDED_MACHINE_TESTS)
        foreach(partition tiles triples)
            add_test(NAME native_reuse_ring_${sweep}_${partition}
                COMMAND instanced_solver_benchmark --method native --template-ordering
                    --tiled "${radial_machine_tiled_fixture}" --reuse-sweep ${sweep} ${partition})
            set_tests_properties(native_reuse_ring_${sweep}_${partition} PROPERTIES
                ENVIRONMENT "XFEMM_SOLVER_BACKEND=legacy;XFEMM_LEGACY_PCG_STORAGE=packed"
                LABELS "magnetics;solver;instanced;native;AGE;machine;L7;extended-machine"
                TIMEOUT 4200 RUN_SERIAL TRUE)
            add_test(NAME native_implicit_ring_${sweep}_${partition}
                COMMAND instanced_solver_benchmark --method native --template-ordering
                    --tiled "${radial_machine_tiled_fixture}" --implicit-sweep ${sweep} ${partition})
            set_tests_properties(native_implicit_ring_${sweep}_${partition} PROPERTIES
                ENVIRONMENT "XFEMM_SOLVER_BACKEND=legacy;XFEMM_LEGACY_PCG_STORAGE=packed"
                LABELS "magnetics;solver;instanced;native;AGE;machine;L8;extended-machine"
                TIMEOUT 4200 RUN_SERIAL TRUE)
        endforeach()
    endif()
endforeach()

# Isolated L9 session. Warm points must use a checked full seed. Timing
# comparisons and comparisons across processes belong in the offline runner.
add_test(NAME instanced_linear_qualification
    COMMAND instanced_solver_benchmark --method native --template-ordering --instance-divisor 6
        --tiled "${radial_machine_tiled_fixture}" --stiffness-cache on --batch-volume
        --qualify loads implicit warm "${CMAKE_CURRENT_BINARY_DIR}/qualified-sector.bin")
set_tests_properties(instanced_linear_qualification PROPERTIES
    LABELS "magnetics;solver;instanced;native;AGE;machine;L9" TIMEOUT 240
    FAIL_REGULAR_EXPRESSION "benchmark failed"
    PASS_REGULAR_EXPRESSION "qualification sweep=loads plan=implicit mode=warm .*point=5 .*seed=1 retry=0")

# M1 checks every recovered tangent solve, then compares the converged
# field and physical outputs with an independent cold nonlinear session.
add_test(NAME instanced_newton_sector
    COMMAND instanced_solver_benchmark --method native --template-ordering --instance-divisor 6
        --tiled "${radial_machine_tiled_fixture}" --stiffness-cache on --batch-volume
        --verify-newton tiles loaded)
set_tests_properties(instanced_newton_sector PROPERTIES
    LABELS "magnetics;solver;instanced;native;AGE;machine;M1" TIMEOUT 600
    ENVIRONMENT "PETSC_OPTIONS=-ksp_rtol 1e-12 -ksp_max_it 4000"
    FAIL_REGULAR_EXPRESSION "benchmark failed"
    PASS_REGULAR_EXPRESSION "newton_check plan=tiles point=0 nodes=40694 retained=1184")

# M2 reverses a winding around one tooth and verifies the steel tangent
# at the actual iterate before scatter, including the final assembly.
add_test(NAME instanced_newton_tooth
    COMMAND instanced_solver_benchmark --method native --template-ordering --instance-divisor 6
        --tiled "${radial_machine_tiled_fixture}" --stiffness-cache on --batch-volume
        --verify-newton tiles tooth)
set_tests_properties(instanced_newton_tooth PROPERTIES
    LABELS "magnetics;solver;instanced;native;AGE;machine;M2" TIMEOUT 900
    ENVIRONMENT "PETSC_OPTIONS=-ksp_rtol 1e-12 -ksp_max_it 4000"
    FAIL_REGULAR_EXPRESSION "benchmark failed"
    PASS_REGULAR_EXPRESSION "newton_check plan=tiles point=1 nodes=40694 retained=1184")

# M3 changes partition in the same session, keeping the rotor domain
# unchanged. Check the reverse order to the published measurements.
if(XFEMM_ENABLE_EXTENDED_MACHINE_TESTS)
    add_test(NAME instanced_newton_symbolic
        COMMAND instanced_solver_benchmark --method native --template-ordering --instance-divisor 6
            --tiled "${radial_machine_tiled_fixture}" --stiffness-cache on --batch-volume
            --verify-newton triples symbolic)
    set_tests_properties(instanced_newton_symbolic PROPERTIES
        LABELS "magnetics;solver;instanced;native;AGE;machine;M3;extended-machine"
        TIMEOUT 4200 RUN_SERIAL TRUE
        ENVIRONMENT "XFEMM_SOLVER_BACKEND=legacy;XFEMM_LEGACY_PCG_STORAGE=packed"
        FAIL_REGULAR_EXPRESSION "benchmark failed"
        PASS_REGULAR_EXPRESSION "newton_check plan=tiles point=1 nodes=40694 retained=1184")

    # M4 checks both recovered paths against each other and a cold
    # ordinary solution, including the M2 local saturation fixture.
    # M5 also checks exact-repeat exits, changed drives and an explicit
    # retry budget. Both series keep the same cold physical controls.
    # M6 changes the candidate to full PCG with lagged block factors.
    foreach(mode hybrid hybrid-tooth warm warm-tooth lagged lagged-tooth)
        if(mode MATCHES "^lagged")
            set(milestone M6)
        elseif(mode MATCHES "^warm")
            set(milestone M5)
        else()
            set(milestone M4)
        endif()
        add_test(NAME instanced_newton_${mode}
            COMMAND instanced_solver_benchmark --method native --template-ordering --instance-divisor 6
                --tiled "${radial_machine_tiled_fixture}" --stiffness-cache on --batch-volume
                --verify-newton tiles ${mode})
        set_tests_properties(instanced_newton_${mode} PROPERTIES
            LABELS "magnetics;solver;instanced;native;AGE;machine;${milestone};extended-machine"
            TIMEOUT 4200 RUN_SERIAL TRUE
            ENVIRONMENT "XFEMM_SOLVER_BACKEND=legacy;XFEMM_LEGACY_PCG_STORAGE=packed"
            FAIL_REGULAR_EXPRESSION "benchmark failed")
    endforeach()
    set_tests_properties(instanced_newton_hybrid PROPERTIES
        PASS_REGULAR_EXPRESSION "newton_check plan=hybrid point=2 nodes=40694 retained=29768 domains=14")
    set_tests_properties(instanced_newton_lagged PROPERTIES
        PASS_REGULAR_EXPRESSION "newton_check plan=tiles point=5 nodes=40694 retained=1184")
    set_tests_properties(instanced_newton_lagged-tooth PROPERTIES
        PASS_REGULAR_EXPRESSION "newton_check plan=tiles point=1 nodes=40694 retained=1184")
    set_tests_properties(instanced_newton_warm PROPERTIES
        PASS_REGULAR_EXPRESSION "newton_check plan=hybrid point=5 nodes=40694 retained=29768 domains=14")
    set_tests_properties(instanced_newton_hybrid-tooth instanced_newton_warm-tooth PROPERTIES
        PASS_REGULAR_EXPRESSION "newton_check plan=hybrid point=1 nodes=40694 retained=29768 domains=14")

    # M7 exports logical fields without a second solver in the measured process.
    add_test(NAME instanced_newton_qualification
        COMMAND instanced_solver_benchmark --method native --template-ordering --instance-divisor 6
            --tiled "${radial_machine_tiled_fixture}" --stiffness-cache on --batch-volume
            --qualify-newton tooth short-triples warm "${CMAKE_CURRENT_BINARY_DIR}/newton-tooth.bin")
    set_tests_properties(instanced_newton_qualification PROPERTIES
        LABELS "magnetics;solver;instanced;native;AGE;machine;M7;extended-machine"
        TIMEOUT 4200 RUN_SERIAL TRUE
        ENVIRONMENT "XFEMM_SOLVER_BACKEND=legacy;XFEMM_LEGACY_PCG_STORAGE=packed"
        FAIL_REGULAR_EXPRESSION "benchmark failed"
        PASS_REGULAR_EXPRESSION "qualification sweep=tooth plan=short-triples mode=warm .*point=1 .*seed=1 retry=0 .*budget=32 .*name3=test_tooth current3=-5")
endif()

add_test(NAME instanced_linear_capture
    COMMAND instanced_solver_benchmark --method native --template-ordering --instance-divisor 6
        --tiled "${radial_machine_tiled_fixture}"
        --linear-experiment "${CMAKE_CURRENT_BINARY_DIR}/linear-sector")
set_tests_properties(instanced_linear_capture PROPERTIES
    LABELS "magnetics;solver;instanced;benchmark" TIMEOUT 90
    FAIL_REGULAR_EXPRESSION "benchmark failed"
    PASS_REGULAR_EXPRESSION "linear_experiment current_A=1.25 inner_deg=5.25 nodes=40694")
# vi:expandtab:tabstop=4 shiftwidth=4:

if(XFEMM_ENABLE_NEWTON_CHOLMOD)
    target_include_directories(native_retained_system_test SYSTEM PRIVATE ${CHOLMOD_INCLUDE_DIR})
    target_compile_definitions(native_retained_system_test PRIVATE XFEMM_ENABLE_NEWTON_CHOLMOD)
    target_include_directories(native_static2d_test SYSTEM PRIVATE ${CHOLMOD_INCLUDE_DIR})
    target_compile_definitions(native_static2d_test PRIVATE XFEMM_ENABLE_NEWTON_CHOLMOD)
endif()
if(XFEMM_ENABLE_TRACE_REPLAY)
    add_executable(native_local_replay native_local_replay.cpp)
    target_include_directories(native_local_replay SYSTEM PRIVATE ${CHOLMOD_INCLUDE_DIR})
    target_link_libraries(native_local_replay PRIVATE fsolver ${CHOLMOD_LIBRARY})
    add_test(NAME native_local_replay_small COMMAND native_local_replay --self-test)
    set_tests_properties(native_local_replay_small PROPERTIES LABELS "solver;native;unit")
    add_executable(native_trace_replay native_trace_replay.cpp)
    target_include_directories(native_trace_replay SYSTEM PRIVATE ${CHOLMOD_INCLUDE_DIR})
    target_link_libraries(native_trace_replay PRIVATE femm ${CHOLMOD_LIBRARY})
    add_test(NAME native_trace_replay_small COMMAND native_trace_replay --self-test)
    set_tests_properties(native_trace_replay_small PROPERTIES LABELS "solver;native;unit")
endif()

# Separate diagnostic binary. Interpose only on xfemm's outer KSPSolve
# calls, leaving PETSc's internal smoothers and production builds alone.
if(XFEMM_USE_PETSc AND CMAKE_SYSTEM_NAME STREQUAL "Linux" AND NOT BUILD_SHARED_LIBS)
    add_executable(native_gamg_study EXCLUDE_FROM_ALL native_machine_g5_5_test.cpp GamgStudy.cpp)
    add_executable(instanced_gamg_study EXCLUDE_FROM_ALL instanced_solver_benchmark.cpp GamgStudy.cpp)
    foreach(study native_gamg_study instanced_gamg_study)
        target_compile_definitions(${study} PRIVATE XFEMM_GAMG_STUDY)
        target_include_directories(${study} SYSTEM PRIVATE "$<TARGET_PROPERTY:femm,INCLUDE_DIRECTORIES>")
        target_link_options(${study} PRIVATE "-Wl,--wrap=KSPSolve")
        target_link_libraries(${study} PRIVATE native_equivalence)
    endforeach()
endif()
