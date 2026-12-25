add_executable(cspars_multiply_test cspars_multiply_test.cpp)
target_link_libraries(cspars_multiply_test PRIVATE femm)

add_test(NAME cspars_multiply COMMAND cspars_multiply_test)
set_tests_properties(cspars_multiply PROPERTIES LABELS "libfemm;unit")

add_executable(legacy_pcg_test legacy_pcg_test.cpp)
target_link_libraries(legacy_pcg_test PRIVATE femm)
add_test(NAME legacy_pcg COMMAND legacy_pcg_test)
set_tests_properties(legacy_pcg PROPERTIES LABELS "libfemm;solver;unit;regression")

add_executable(material_curve_test material_curve_test.cpp)
target_link_libraries(material_curve_test PRIVATE femm)

add_test(NAME material_curve COMMAND material_curve_test)
set_tests_properties(material_curve PROPERTIES LABELS "libfemm;unit")

add_executable(solver_mesh_validator_test solver_mesh_validator_test.cpp)
target_link_libraries(solver_mesh_validator_test PRIVATE femm)

add_test(NAME solver_mesh_validator COMMAND solver_mesh_validator_test)
set_tests_properties(solver_mesh_validator PROPERTIES LABELS "libfemm;mesh;unit")

add_executable(instanced_mesh_test instanced_mesh_test.cpp)
target_link_libraries(instanced_mesh_test PRIVATE femm)

add_test(NAME instanced_mesh_materializer COMMAND instanced_mesh_test)
set_tests_properties(instanced_mesh_materializer PROPERTIES
    LABELS "libfemm;mesh;instanced;unit")

add_executable(instanced_mesh_hash_test instanced_mesh_hash_test.cpp)
target_link_libraries(instanced_mesh_hash_test PRIVATE femm)

add_test(NAME instanced_mesh_hashing COMMAND instanced_mesh_hash_test)
set_tests_properties(instanced_mesh_hashing PROPERTIES
    LABELS "libfemm;mesh;instanced;unit")

add_executable(logical_mesh_view_test logical_mesh_view_test.cpp)
target_link_libraries(logical_mesh_view_test PRIVATE femm)

add_test(NAME logical_mesh_view COMMAND logical_mesh_view_test)
set_tests_properties(logical_mesh_view PROPERTIES
    LABELS "libfemm;mesh;instanced;native;unit")

add_executable(instanced_mesh_airgap_test instanced_mesh_airgap_test.cpp)
target_link_libraries(instanced_mesh_airgap_test PRIVATE femm)

add_test(NAME instanced_mesh_airgap COMMAND instanced_mesh_airgap_test)
set_tests_properties(instanced_mesh_airgap PROPERTIES
    LABELS "libfemm;mesh;instanced;unit")

add_executable(instanced_mesh_sector_test instanced_mesh_sector_test.cpp)
target_link_libraries(instanced_mesh_sector_test PRIVATE femm)

add_test(NAME instanced_mesh_sector COMMAND instanced_mesh_sector_test)
set_tests_properties(instanced_mesh_sector PROPERTIES
    LABELS "libfemm;mesh;instanced;unit")

add_executable(tiled_model_test tiled_model_test.cpp)
target_link_libraries(tiled_model_test PRIVATE femm)

add_test(NAME tiled_model COMMAND tiled_model_test)
set_tests_properties(tiled_model PROPERTIES
    LABELS "libfemm;tiled;unit")

add_executable(tiled_model_json_test tiled_model_json_test.cpp)
target_link_libraries(tiled_model_json_test PRIVATE femm)

add_test(NAME tiled_model_json COMMAND tiled_model_json_test)
set_tests_properties(tiled_model_json PROPERTIES
    LABELS "libfemm;tiled;unit")

add_executable(copy_transform_test copy_transform_test.cpp)
target_link_libraries(copy_transform_test PRIVATE femm)

add_test(NAME copy_transform COMMAND copy_transform_test)
set_tests_properties(copy_transform PROPERTIES LABELS "libfemm;geometry;unit;regression")

if(XFEMM_USE_PETSc)
    add_executable(petsc_gamg_guard_test petsc_gamg_guard_test.cpp)
    target_include_directories(petsc_gamg_guard_test PRIVATE ${PETSC_INCLUDE_DIRS})
    target_link_libraries(petsc_gamg_guard_test PRIVATE femm)
    add_test(NAME petsc_gamg_guard COMMAND petsc_gamg_guard_test -malloc_debug)
    set_tests_properties(petsc_gamg_guard PROPERTIES ENVIRONMENT "PETSC_OPTIONS="
        SKIP_RETURN_CODE 77 LABELS "libfemm;solver;petsc;unit;regression")

    add_executable(petsc_rhs_norm_test petsc_rhs_norm_test.cpp)
    target_include_directories(petsc_rhs_norm_test PRIVATE ${PETSC_INCLUDE_DIRS})
    target_link_libraries(petsc_rhs_norm_test PRIVATE femm)
    add_test(NAME petsc_rhs_norm COMMAND petsc_rhs_norm_test -ksp_type cg -pc_type none)
    set_tests_properties(petsc_rhs_norm PROPERTIES LABELS "libfemm;solver;petsc;unit;regression")

    add_executable(petsc_sparse_preallocation_test petsc_sparse_preallocation_test.cpp)
    target_include_directories(petsc_sparse_preallocation_test PRIVATE ${PETSC_INCLUDE_DIRS})
    target_link_libraries(petsc_sparse_preallocation_test PRIVATE femm)
    add_test(NAME petsc_sparse_preallocation COMMAND petsc_sparse_preallocation_test -malloc_debug)
    set_tests_properties(petsc_sparse_preallocation PROPERTIES
        LABELS "libfemm;solver;petsc;unit;regression")
endif()
