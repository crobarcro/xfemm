add_library(fsolver STATIC 
    AnalysisSession.cpp
    FSolverAnalysisBackend.cpp
    fsolver.cpp
    harmonic2d.cpp
    harmonicaxi.cpp
    NativeLocalSchur.cpp
    NativePartitionChanges.cpp
    NativeRetainedSystem.cpp
    native_static2d.cpp
    static2d.cpp
    staticaxi.cpp
    )
target_include_directories(fsolver PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}> $<INSTALL_INTERFACE:include>)
find_package(Threads REQUIRED)
target_link_libraries(fsolver PUBLIC femm fmesher Threads::Threads)

add_executable(fsolver-bin
    main.cpp
    )

set_target_properties(fsolver-bin
    PROPERTIES OUTPUT_NAME fsolver)

target_link_libraries(fsolver-bin fsolver)

option(XFEMM_ENABLE_NEWTON_CHOLMOD "Enable optional AMD Cholesky for exact Newton interfaces" OFF)
option(XFEMM_ENABLE_TRACE_REPLAY "Build the Newton interface replay benchmark" OFF)
if(XFEMM_ENABLE_TRACE_REPLAY OR XFEMM_ENABLE_NEWTON_CHOLMOD)
    find_path(CHOLMOD_INCLUDE_DIR cholmod.h PATH_SUFFIXES suitesparse)
    find_library(CHOLMOD_LIBRARY cholmod)
    if(NOT CHOLMOD_INCLUDE_DIR OR NOT CHOLMOD_LIBRARY)
        message(FATAL_ERROR "Newton Cholesky and trace replay require SuiteSparse CHOLMOD")
    endif()
endif()
if(XFEMM_ENABLE_NEWTON_CHOLMOD)
    message(STATUS "Newton CHOLMOD enabled. Review Supernodal and fsolver licenses before redistribution.")
    target_include_directories(fsolver SYSTEM PRIVATE ${CHOLMOD_INCLUDE_DIR})
    target_compile_definitions(fsolver PRIVATE XFEMM_ENABLE_NEWTON_CHOLMOD)
    target_link_libraries(fsolver PRIVATE ${CHOLMOD_LIBRARY})
endif()

add_subdirectory(test)

install(
    TARGETS fsolver-bin
    RUNTIME DESTINATION bin
    COMPONENT "cli")
# vi:expandtab:tabstop=4 shiftwidth=4:
