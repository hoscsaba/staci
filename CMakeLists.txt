cmake_minimum_required(VERSION 3.16)

project(staci VERSION 2.0.0 LANGUAGES C CXX)
# One version source for CLI banners, including optional MATLAB builds.
add_compile_definitions(STACI_VERSION="${PROJECT_VERSION}")

# Collect all .cpp files.
file(GLOB_RECURSE SRC_FILES CONFIGURE_DEPENDS
    "${PROJECT_SOURCE_DIR}/src/*.cpp"
)

# Staci.cpp is the main implementation file. These utility programs have their
# own entry points and are not part of the staci executable.
set(MAIN_FILE "${PROJECT_SOURCE_DIR}/src/Staci.cpp")
set(EXCLUDE_FILES
    "${PROJECT_SOURCE_DIR}/src/staci_quality_validate.cpp"
    "${PROJECT_SOURCE_DIR}/src/staci_validate.cpp"
    "${PROJECT_SOURCE_DIR}/src/staci_flush.cpp"
    "${PROJECT_SOURCE_DIR}/src/flushing.cpp"
    "${PROJECT_SOURCE_DIR}/src/flushing_plan.cpp"
    "${PROJECT_SOURCE_DIR}/src/HydrantOutlet.cpp"
    "${PROJECT_SOURCE_DIR}/src/staci_calibrate.cpp"
    "${PROJECT_SOURCE_DIR}/src/staci_split.cpp"
    "${PROJECT_SOURCE_DIR}/src/data_io_2.cpp"
)
list(REMOVE_ITEM SRC_FILES ${MAIN_FILE} ${EXCLUDE_FILES}
    "${PROJECT_SOURCE_DIR}/src/diagnostics.cpp")
add_library(staci_diagnostics STATIC src/diagnostics.cpp)
target_compile_features(staci_diagnostics PUBLIC cxx_std_17)
target_include_directories(staci_diagnostics PUBLIC "${PROJECT_SOURCE_DIR}/include/staci")

add_executable(${PROJECT_NAME} src/staci_main.cpp)

# Compile the common hydraulic solver once for the CLI tools and C++ examples.
# MATLAB retains its separate Eigen/PIC variant below.
set(STACI_CORE_SOURCES ${SRC_FILES} ${MAIN_FILE})
list(REMOVE_ITEM STACI_CORE_SOURCES "${PROJECT_SOURCE_DIR}/src/staci_main.cpp")
add_library(staci_core STATIC ${STACI_CORE_SOURCES}
    src/HydrantOutlet.cpp src/flushing.cpp src/flushing_plan.cpp)
target_compile_features(staci_core PUBLIC cxx_std_17)
target_include_directories(staci_core PUBLIC "${PROJECT_SOURCE_DIR}/include/staci")
find_package(nlohmann_json 3.2.0 CONFIG REQUIRED)
find_package(Eigen3 CONFIG REQUIRED)
target_link_libraries(staci_core PUBLIC Eigen3::Eigen)
target_link_libraries(staci_diagnostics PRIVATE nlohmann_json::nlohmann_json)
target_link_libraries(staci_core PUBLIC nlohmann_json::nlohmann_json)
target_link_libraries(${PROJECT_NAME} PRIVATE staci_core)
add_executable(staci_flush src/staci_flush.cpp)
target_link_libraries(staci_flush PRIVATE staci_core)


option(STACI_BUILD_OPTIMIZERS "Build the pagmo2-based calibrate and split tools" ON)
option(STACI_BUILD_MATLAB_MEX
    "Build the optional general in-memory MATLAB interface" OFF)
option(STACI_BUILD_CPP_EXAMPLES "Build the user-facing C++ examples" ON)
add_executable(staci_validate src/staci_validate.cpp)
target_link_libraries(staci_validate PRIVATE staci_core nlohmann_json::nlohmann_json)
add_executable(staci_quality_validate src/staci_quality_validate.cpp)
target_link_libraries(staci_quality_validate PRIVATE staci_core)
set(STACI_EXECUTABLE_TARGETS ${PROJECT_NAME} staci_flush staci_validate staci_quality_validate)

if(STACI_BUILD_OPTIMIZERS)
    find_package(Pagmo CONFIG REQUIRED)
    find_package(Eigen3 CONFIG REQUIRED)
    find_package(igraph CONFIG REQUIRED)

    add_executable(staci_calibrate
        "${PROJECT_SOURCE_DIR}/src/staci_calibrate.cpp"
    )
    target_link_libraries(staci_calibrate PRIVATE staci_core Pagmo::pagmo)

    add_executable(staci_split
        "${PROJECT_SOURCE_DIR}/src/staci_split.cpp"
    )
    target_link_libraries(staci_split PRIVATE staci_core Pagmo::pagmo Eigen3::Eigen igraph::igraph)

    # Debian/Ubuntu place generated igraph headers in a multiarch directory
    # that some igraph CMake packages omit from their imported target.
    get_target_property(STACI_IGRAPH_INCLUDE_DIRS igraph::igraph INTERFACE_INCLUDE_DIRECTORIES)
    find_path(STACI_IGRAPH_CONFIG_INCLUDE_DIR
        NAMES igraph_version.h
        HINTS ${STACI_IGRAPH_INCLUDE_DIRS}
        PATH_SUFFIXES "${CMAKE_LIBRARY_ARCHITECTURE}/igraph" igraph
    )
    if(NOT STACI_IGRAPH_CONFIG_INCLUDE_DIR)
        message(FATAL_ERROR "Cannot find igraph generated headers (igraph_version.h)")
    endif()
    target_include_directories(staci_split SYSTEM PRIVATE "${STACI_IGRAPH_CONFIG_INCLUDE_DIR}")
    list(APPEND STACI_EXECUTABLE_TARGETS staci_calibrate staci_split)
endif()

if(STACI_BUILD_CPP_EXAMPLES)
    add_executable(staci_example_hydraulics
        "${PROJECT_SOURCE_DIR}/examples/cpp/basic_hydraulics.cpp"
    )
    add_executable(staci_example_epanet_inp
        "${PROJECT_SOURCE_DIR}/examples/cpp/epanet_inp_hydraulics.cpp"
    )
    target_link_libraries(staci_example_hydraulics PRIVATE staci_core)
    target_link_libraries(staci_example_epanet_inp PRIVATE staci_core)
    target_compile_definitions(staci_example_hydraulics PRIVATE
        STACI_SOURCE_DIR="${PROJECT_SOURCE_DIR}")
    target_compile_definitions(staci_example_epanet_inp PRIVATE
        STACI_SOURCE_DIR="${PROJECT_SOURCE_DIR}")
    list(APPEND STACI_EXECUTABLE_TARGETS
        staci_example_hydraulics staci_example_epanet_inp)

    set(STACI_EPANET_TOOLKIT_ROOT "" CACHE PATH
        "Optional root of an official OWA EPANET toolkit build for the C++ EPS comparison example")
    find_path(STACI_EPANET_TOOLKIT_INCLUDE_DIR
        NAMES epanet2_2.h
        HINTS
            "${STACI_EPANET_TOOLKIT_ROOT}"
            "${STACI_EPANET_TOOLKIT_ROOT}/src"
            "$ENV{EPANET_ROOT}"
            "${PROJECT_BINARY_DIR}/epanet-reference/src"
            "${PROJECT_SOURCE_DIR}/build/epanet-reference/src"
        PATH_SUFFIXES include
    )
    find_library(STACI_EPANET_TOOLKIT_LIBRARY
        NAMES epanet2 libepanet2
        HINTS
            "${STACI_EPANET_TOOLKIT_ROOT}"
            "${STACI_EPANET_TOOLKIT_ROOT}/build"
            "$ENV{EPANET_ROOT}"
            "${PROJECT_BINARY_DIR}/epanet-reference/build"
            "${PROJECT_SOURCE_DIR}/build/epanet-reference/build"
        PATH_SUFFIXES lib lib64 bin
    )
    if(STACI_EPANET_TOOLKIT_INCLUDE_DIR AND STACI_EPANET_TOOLKIT_LIBRARY)
        add_executable(staci_example_epanet_eps_compare
            "${PROJECT_SOURCE_DIR}/examples/cpp/epanet_staci_eps_compare.cpp"
        )
        target_compile_definitions(staci_example_epanet_eps_compare PRIVATE
            STACI_SOURCE_DIR="${PROJECT_SOURCE_DIR}")
        target_include_directories(staci_example_epanet_eps_compare PRIVATE
            "${STACI_EPANET_TOOLKIT_INCLUDE_DIR}")
        target_link_libraries(staci_example_epanet_eps_compare PRIVATE staci_core
            "${STACI_EPANET_TOOLKIT_LIBRARY}")
        get_filename_component(STACI_EPANET_TOOLKIT_LIBRARY_DIR
            "${STACI_EPANET_TOOLKIT_LIBRARY}" DIRECTORY)
        set_target_properties(staci_example_epanet_eps_compare PROPERTIES
            BUILD_RPATH "${STACI_EPANET_TOOLKIT_LIBRARY_DIR}")
        list(APPEND STACI_EXECUTABLE_TARGETS
            staci_example_epanet_eps_compare)
        message(STATUS "C++ EPANET EPS comparison example: enabled")
    else()
        message(STATUS
            "C++ EPANET EPS comparison example: disabled (official EPANET toolkit not found; set STACI_EPANET_TOOLKIT_ROOT)")
    endif()
endif()

foreach(staci_target IN LISTS STACI_EXECUTABLE_TARGETS ITEMS staci_core)
    target_link_libraries(${staci_target} PRIVATE nlohmann_json::nlohmann_json)
    target_compile_features(${staci_target} PRIVATE cxx_std_17)
    set_target_properties(${staci_target} PROPERTIES CXX_EXTENSIONS OFF)
    target_include_directories(${staci_target} PRIVATE
        "${PROJECT_SOURCE_DIR}/include/staci"
    )
endforeach()

# M_PI is available by default with GCC and Clang, but MSVC requires this
# definition before including <cmath> or <math.h>.
if(MSVC)
    foreach(staci_target IN LISTS STACI_EXECUTABLE_TARGETS ITEMS staci_core)
        target_compile_definitions(${staci_target} PRIVATE _USE_MATH_DEFINES)
    endforeach()
endif()

# HDF5 is optional at build time so the legacy executable remains portable on
# minimal systems. When present, EPS runs write the chunked STACI EPS OUTPUT v1
# file in addition to the SI CSV and JSON outputs.
option(STACI_ENABLE_HDF5 "Enable chunked HDF5 output for EPANET EPS runs" ON)
set(STACI_HAS_HDF5 OFF)
if(STACI_ENABLE_HDF5)
    find_package(HDF5 COMPONENTS C QUIET)
    if(HDF5_FOUND)
        set(STACI_HAS_HDF5 ON)
        foreach(staci_target IN LISTS STACI_EXECUTABLE_TARGETS ITEMS staci_core)
            target_compile_definitions(${staci_target} PRIVATE STACI_HAS_HDF5=1)
        endforeach()
        if(TARGET HDF5::HDF5)
            foreach(staci_target IN LISTS STACI_EXECUTABLE_TARGETS ITEMS staci_core)
                target_link_libraries(${staci_target} PRIVATE HDF5::HDF5)
            endforeach()
        else()
            foreach(staci_target IN LISTS STACI_EXECUTABLE_TARGETS ITEMS staci_core)
                target_include_directories(${staci_target} PRIVATE ${HDF5_INCLUDE_DIRS})
                target_link_libraries(${staci_target} PRIVATE ${HDF5_LIBRARIES})
            endforeach()
        endif()
        find_program(STACI_H5DUMP_EXECUTABLE NAMES h5dump
            HINTS "${HDF5_ROOT}/bin")
        message(STATUS "HDF5 EPS output: enabled (${HDF5_VERSION})")
    else()
        message(WARNING
            "HDF5 was not found. STACI will build, but EPS runs will only write SI CSV and JSON files. "
            "Install the HDF5 development package or set HDF5_ROOT to enable .h5 output.")
    endif()
endif()

# Modern SuiteSparse installations provide an imported UMFPACK target that
# carries all required include paths and transitive dependencies. This is the
# preferred path on Windows (for example with vcpkg), Linux, and macOS.
find_package(UMFPACK CONFIG QUIET)

if(TARGET SuiteSparse::UMFPACK)
    foreach(staci_target IN LISTS STACI_EXECUTABLE_TARGETS ITEMS staci_core)
        target_link_libraries(${staci_target} PRIVATE SuiteSparse::UMFPACK)
    endforeach()
elseif(TARGET SuiteSparse::UMFPACK_static)
    foreach(staci_target IN LISTS STACI_EXECUTABLE_TARGETS ITEMS staci_core)
        target_link_libraries(${staci_target} PRIVATE SuiteSparse::UMFPACK_static)
    endforeach()
else()
    # Some Linux distributions ship SuiteSparse without CMake package files.
    # Fall back to normal CMake searches; callers can use CMAKE_PREFIX_PATH or
    # the SUITESPARSE_ROOT environment variable for a non-standard install.
    find_path(SUITESPARSE_INCLUDE_DIR
        NAMES umfpack.h
        HINTS "$ENV{SUITESPARSE_ROOT}"
        PATH_SUFFIXES include/suitesparse include SuiteSparse
    )

    find_library(SUITESPARSE_UMFPACK_LIBRARY
        NAMES umfpack
        HINTS "$ENV{SUITESPARSE_ROOT}"
        PATH_SUFFIXES lib lib64
    )
    find_library(SUITESPARSE_CHOLMOD_LIBRARY
        NAMES cholmod
        HINTS "$ENV{SUITESPARSE_ROOT}"
        PATH_SUFFIXES lib lib64
    )
    find_library(SUITESPARSE_AMD_LIBRARY
        NAMES amd
        HINTS "$ENV{SUITESPARSE_ROOT}"
        PATH_SUFFIXES lib lib64
    )
    find_library(SUITESPARSE_COLAMD_LIBRARY
        NAMES colamd
        HINTS "$ENV{SUITESPARSE_ROOT}"
        PATH_SUFFIXES lib lib64
    )
    find_library(SUITESPARSE_CONFIG_LIBRARY
        NAMES suitesparseconfig
        HINTS "$ENV{SUITESPARSE_ROOT}"
        PATH_SUFFIXES lib lib64
    )

    include(FindPackageHandleStandardArgs)
    find_package_handle_standard_args(SuiteSparse REQUIRED_VARS
        SUITESPARSE_INCLUDE_DIR
        SUITESPARSE_UMFPACK_LIBRARY
        SUITESPARSE_CHOLMOD_LIBRARY
        SUITESPARSE_AMD_LIBRARY
        SUITESPARSE_COLAMD_LIBRARY
        SUITESPARSE_CONFIG_LIBRARY
    )

    if(NOT SuiteSparse_FOUND)
        message(FATAL_ERROR
            "SuiteSparse/UMFPACK development files were not found. "
            "With vcpkg, install suitesparse-umfpack:x64-windows and configure "
            "with the vcpkg toolchain; the suitesparse umbrella package does not "
            "include UMFPACK by default. For other installations, set "
            "CMAKE_PREFIX_PATH or SUITESPARSE_ROOT to the SuiteSparse prefix.")
    endif()

    foreach(staci_target IN LISTS STACI_EXECUTABLE_TARGETS ITEMS staci_core)
        target_include_directories(${staci_target} PRIVATE "${SUITESPARSE_INCLUDE_DIR}")
        target_link_libraries(${staci_target} PRIVATE
            "${SUITESPARSE_UMFPACK_LIBRARY}"
            "${SUITESPARSE_CHOLMOD_LIBRARY}"
            "${SUITESPARSE_AMD_LIBRARY}"
            "${SUITESPARSE_COLAMD_LIBRARY}"
            "${SUITESPARSE_CONFIG_LIBRARY}"
        )
    endforeach()
endif()

if(STACI_BUILD_MATLAB_MEX)
    find_package(Matlab REQUIRED COMPONENTS MEX_COMPILER MX_LIBRARY)
    # This adapter deliberately uses the stable C MEX entry point. Recent
    # FindMatlab versions otherwise add the C++ MEX export map whenever the
    # optional C++ API libraries happen to be installed, even for a C entry
    # source, which produces unresolved mexFunctionAdapter symbols on macOS.
    set(Matlab_HAS_CPP_API FALSE)
    set(STACI_MATLAB_CORE_SOURCES ${SRC_FILES} ${MAIN_FILE})
    list(REMOVE_ITEM STACI_MATLAB_CORE_SOURCES
        "${PROJECT_SOURCE_DIR}/src/staci_main.cpp"
    )
    add_library(staci_matlab_core STATIC
        "${PROJECT_SOURCE_DIR}/matlab/staci_mex.cpp"
        ${STACI_MATLAB_CORE_SOURCES}
    )
    target_compile_features(staci_matlab_core PRIVATE cxx_std_17)
    set_target_properties(staci_matlab_core PROPERTIES
        CXX_EXTENSIONS OFF
        POSITION_INDEPENDENT_CODE ON
    )
    target_include_directories(staci_matlab_core PRIVATE
        "${PROJECT_SOURCE_DIR}/include/staci"
        ${Matlab_INCLUDE_DIRS}
    )
    find_package(Eigen3 CONFIG REQUIRED)
    target_compile_definitions(staci_matlab_core PRIVATE
        STACI_USE_EIGEN_SPARSE=1)
    target_link_libraries(staci_matlab_core PRIVATE Eigen3::Eigen nlohmann_json::nlohmann_json)
    matlab_add_mex(NAME staci_mex
        SRC "${PROJECT_SOURCE_DIR}/matlab/staci_mex_entry.c"
        LINK_TO staci_matlab_core
    )
    set_target_properties(staci_mex PROPERTIES
        LIBRARY_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/matlab"
        RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/matlab"
        LIBRARY_OUTPUT_DIRECTORY_RELEASE "${CMAKE_BINARY_DIR}/matlab"
        LIBRARY_OUTPUT_DIRECTORY_DEBUG "${CMAKE_BINARY_DIR}/matlab"
        LIBRARY_OUTPUT_DIRECTORY_RELWITHDEBINFO "${CMAKE_BINARY_DIR}/matlab"
        RUNTIME_OUTPUT_DIRECTORY_RELEASE "${CMAKE_BINARY_DIR}/matlab"
        RUNTIME_OUTPUT_DIRECTORY_DEBUG "${CMAKE_BINARY_DIR}/matlab"
        RUNTIME_OUTPUT_DIRECTORY_RELWITHDEBINFO "${CMAKE_BINARY_DIR}/matlab"
    )
    if(MSVC)
        target_compile_definitions(staci_matlab_core PRIVATE _USE_MATH_DEFINES)
    endif()
endif()

include(GNUInstallDirs)
install(TARGETS ${STACI_EXECUTABLE_TARGETS}
    RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}"
)

include(CTest)
if(BUILD_TESTING)
    add_test(NAME staci_help
        COMMAND $<TARGET_FILE:${PROJECT_NAME}> --help)
    set_tests_properties(staci_help PROPERTIES
        PASS_REGULAR_EXPRESSION "staci hasznalata"
        LABELS "cli;smoke")

    if(TARGET staci_example_hydraulics)
        add_test(NAME cpp_example_hydraulics
            COMMAND $<TARGET_FILE:staci_example_hydraulics>)
        set_tests_properties(cpp_example_hydraulics PROPERTIES
            LABELS "example;cpp;hydraulics")
    endif()
    if(TARGET staci_example_epanet_inp)
        add_test(NAME cpp_example_epanet_inp
            COMMAND $<TARGET_FILE:staci_example_epanet_inp>)
        set_tests_properties(cpp_example_epanet_inp PROPERTIES
            LABELS "example;cpp;epanet;hydraulics")
    endif()
    if(TARGET staci_example_epanet_eps_compare)
        add_test(NAME cpp_example_epanet_eps_compare
            COMMAND $<TARGET_FILE:staci_example_epanet_eps_compare>
                    "${PROJECT_SOURCE_DIR}/tests/epanet_eps_smoke.inp"
                    "${CMAKE_CURRENT_BINARY_DIR}/cpp-example-eps-results")
        set_tests_properties(cpp_example_epanet_eps_compare PROPERTIES
            LABELS "example;cpp;epanet;eps;reference"
            TIMEOUT 120)
    endif()
    add_executable(staci_age_transport_test "${PROJECT_SOURCE_DIR}/tests/test_age_transport.cpp")
    target_link_libraries(staci_age_transport_test PRIVATE staci_core)
    add_test(NAME age_transport COMMAND $<TARGET_FILE:staci_age_transport_test>)
    set_tests_properties(age_transport PROPERTIES LABELS "quality;water_age;unit;release")
    add_executable(staci_tracer_transport_test "${PROJECT_SOURCE_DIR}/tests/test_tracer_transport.cpp")
    target_link_libraries(staci_tracer_transport_test PRIVATE staci_core)
    add_test(NAME tracer_transport COMMAND $<TARGET_FILE:staci_tracer_transport_test>)
    set_tests_properties(tracer_transport PROPERTIES LABELS "quality;tracer;unit;release")
    add_executable(staci_epanet_water_age_test
        "${PROJECT_SOURCE_DIR}/tests/test_epanet_water_age.cpp"
        "${PROJECT_SOURCE_DIR}/src/epanet_water_age.cpp"
    )
    target_compile_features(staci_epanet_water_age_test PRIVATE cxx_std_17)
    set_target_properties(staci_epanet_water_age_test PROPERTIES CXX_EXTENSIONS OFF)
    target_include_directories(staci_epanet_water_age_test PRIVATE
        "${PROJECT_SOURCE_DIR}/include/staci")
    add_test(NAME epanet_water_age_model
        COMMAND $<TARGET_FILE:staci_epanet_water_age_test>)
    set_tests_properties(epanet_water_age_model PROPERTIES
        LABELS "epanet;quality;water_age;unit")

    add_executable(staci_epanet_steady_quality_test
        "${PROJECT_SOURCE_DIR}/tests/test_epanet_steady_quality.cpp"
        "${PROJECT_SOURCE_DIR}/src/epanet_steady_quality.cpp"
    )
    add_executable(staci_session_steady_chemistry_test
        "${PROJECT_SOURCE_DIR}/tests/test_session_steady_chemistry.cpp")
    target_link_libraries(staci_session_steady_chemistry_test PRIVATE staci_core)
    add_test(NAME session_steady_chemistry
        COMMAND $<TARGET_FILE:staci_session_steady_chemistry_test>
            "${PROJECT_SOURCE_DIR}/tests/epanet_steady_quality.inp")
    set_tests_properties(session_steady_chemistry PROPERTIES
        LABELS "epanet;quality;steady;session")
    target_compile_features(staci_epanet_steady_quality_test PRIVATE cxx_std_17)
    set_target_properties(staci_epanet_steady_quality_test PROPERTIES CXX_EXTENSIONS OFF)
    target_include_directories(staci_epanet_steady_quality_test PRIVATE
        "${PROJECT_SOURCE_DIR}/include/staci")
    if(TARGET SuiteSparse::UMFPACK)
        target_link_libraries(staci_epanet_steady_quality_test PRIVATE SuiteSparse::UMFPACK)
    elseif(TARGET SuiteSparse::UMFPACK_static)
        target_link_libraries(staci_epanet_steady_quality_test PRIVATE SuiteSparse::UMFPACK_static)
    else()
        target_include_directories(staci_epanet_steady_quality_test PRIVATE
            "${SUITESPARSE_INCLUDE_DIR}")
        target_link_libraries(staci_epanet_steady_quality_test PRIVATE
            "${SUITESPARSE_UMFPACK_LIBRARY}"
            "${SUITESPARSE_CHOLMOD_LIBRARY}"
            "${SUITESPARSE_AMD_LIBRARY}"
            "${SUITESPARSE_COLAMD_LIBRARY}"
            "${SUITESPARSE_CONFIG_LIBRARY}")
    endif()
    add_test(NAME epanet_steady_quality_model
        COMMAND $<TARGET_FILE:staci_epanet_steady_quality_test>)
    set_tests_properties(epanet_steady_quality_model PROPERTIES
        LABELS "epanet;quality;steady;unit;sensitivity")

    set(STACI_EPANET_EXECUTABLE "" CACHE FILEPATH
        "Optional path to the official runepanet executable used by reference tests")
    find_package(Python3 COMPONENTS Interpreter QUIET)
    if(Python3_Interpreter_FOUND)
        add_test(NAME epanet_steady_quality_benchmark
            COMMAND "${Python3_EXECUTABLE}"
                    "${PROJECT_SOURCE_DIR}/tests/compare_steady_quality.py"
                    --staci $<TARGET_FILE:${PROJECT_NAME}>
                    --input "${PROJECT_SOURCE_DIR}/tests/epanet_steady_quality.inp"
                    --work-dir "${CMAKE_CURRENT_BINARY_DIR}/steady-quality-test"
        )
        set_tests_properties(epanet_steady_quality_benchmark PROPERTIES
            WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}"
            TIMEOUT 180
            LABELS "epanet;quality;steady;integration;sensitivity")

        add_custom_target(setup_epanet_reference
            COMMAND "${Python3_EXECUTABLE}"
                    "${PROJECT_SOURCE_DIR}/tests/setup_epanet_reference.py"
                    --build-root "${CMAKE_CURRENT_BINARY_DIR}/epanet-reference"
            WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}"
            COMMENT "Downloading and building the pinned official OWA EPANET 2.2 solver"
            VERBATIM
        )

        set(STACI_EPANET_REFERENCE_INPUTS
            epanet_reference_pipe.inp
            epanet_reference_tcv.inp
            epanet_reference_pattern.inp
            epanet_reference_anytown.inp
            epanet_reference_anytown_chlorine.inp
            epanet_node_metadata.inp
            epanet_pumps.inp
            epanet_eps_smoke.inp
            epanet_controls.inp
            epanet_rules.inp
            epanet_volume_curve.inp
            epanet_reference_tcv_controls.inp
            epanet_reference_tcv_rules.inp
        )
        foreach(epanet_input IN LISTS STACI_EPANET_REFERENCE_INPUTS)
            get_filename_component(epanet_case "${epanet_input}" NAME_WE)
            set(epanet_reference_command
                "${Python3_EXECUTABLE}"
                "${PROJECT_SOURCE_DIR}/tests/compare_epanet_reference.py"
                --staci $<TARGET_FILE:${PROJECT_NAME}>
                --input "${PROJECT_SOURCE_DIR}/tests/${epanet_input}"
                --work-dir "${CMAKE_CURRENT_BINARY_DIR}/epanet-reference-tests/${epanet_case}"
            )
            if(STACI_EPANET_EXECUTABLE)
                list(APPEND epanet_reference_command
                    --epanet "${STACI_EPANET_EXECUTABLE}")
            endif()
            if(epanet_case STREQUAL "epanet_reference_anytown")
                list(APPEND epanet_reference_command
                    --head-rel 0.01
                    --flow-abs 0.016 --flow-rel 0.03
                    --velocity-abs 0.08 --velocity-rel 0.03
                    --headloss-abs 0.4 --headloss-rel 0.05
                    --check-age --age-abs 600
                )
            elseif(epanet_case STREQUAL "epanet_reference_anytown_chlorine")
                list(APPEND epanet_reference_command
                    --head-rel 0.01
                    --flow-abs 0.016 --flow-rel 0.03
                    --velocity-abs 0.08 --velocity-rel 0.03
                    --headloss-abs 0.4 --headloss-rel 0.05
                    --check-chlorine --chlorine-abs 0.00008
                )
            elseif(epanet_case STREQUAL "epanet_node_metadata")
                list(APPEND epanet_reference_command
                    --head-abs 0.006 --flow-abs 0.000000002
                    --headloss-abs 0.006 --check-status
                )
            elseif(epanet_case STREQUAL "epanet_pumps")
                list(APPEND epanet_reference_command
                    --head-abs 0.5 --headloss-abs 0.5 --check-status
                )
            elseif(epanet_case STREQUAL "epanet_eps_smoke")
                list(APPEND epanet_reference_command
                    --head-abs 0.003 --flow-abs 0.0003
                    --velocity-abs 0.01 --headloss-abs 0.003 --check-status
                )
            elseif(epanet_case STREQUAL "epanet_controls")
                list(APPEND epanet_reference_command
                    --head-abs 0.015 --flow-abs 0.00025
                    --velocity-abs 0.004 --headloss-abs 0.015 --check-status
                )
            elseif(epanet_case STREQUAL "epanet_rules")
                list(APPEND epanet_reference_command
                    --head-abs 0.008 --flow-abs 0.001
                    --velocity-abs 0.015 --headloss-abs 0.008 --check-status
                )
            elseif(epanet_case STREQUAL "epanet_volume_curve")
                list(APPEND epanet_reference_command
                    --head-abs 0.03 --flow-abs 0.0003
                    --velocity-abs 0.015 --headloss-abs 0.02 --check-status
                )
            elseif(epanet_case STREQUAL "epanet_reference_tcv_controls" OR
                   epanet_case STREQUAL "epanet_reference_tcv_rules")
                list(APPEND epanet_reference_command
                    --head-abs 0.003 --flow-abs 0.0000002 --velocity-abs 0.00002
                    --headloss-abs 0.003 --check-status
                )
            endif()
            add_test(NAME "${epanet_case}"
                COMMAND ${epanet_reference_command}
            )
            set_tests_properties("${epanet_case}" PROPERTIES
                WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}"
                SKIP_RETURN_CODE 77
                TIMEOUT 120
                LABELS "epanet;hydraulics;reference"
            )
        endforeach()

        add_test(NAME channel_reference_suite
            COMMAND "${Python3_EXECUTABLE}"
                    "${PROJECT_SOURCE_DIR}/tests/run_channel_tests.py"
                    --binary $<TARGET_FILE:${PROJECT_NAME}>
                    --results "${CMAKE_CURRENT_BINARY_DIR}/channel-reference-tests"
        )
        set_tests_properties(channel_reference_suite PROPERTIES
            WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}"
            TIMEOUT 180
            LABELS "channel;hydraulics;reference"
        )
        add_test(NAME channel_network_merge_split
            COMMAND "${Python3_EXECUTABLE}"
                    "${PROJECT_SOURCE_DIR}/tests/run_channel_network_test.py"
                    --binary $<TARGET_FILE:${PROJECT_NAME}>
                    --network "${PROJECT_SOURCE_DIR}/tests/channel_network_merge_split.spr"
                    --results "${CMAKE_CURRENT_BINARY_DIR}/channel-network-test"
                    --timeout 90
                    --max-iterations 100
        )
        set_tests_properties(channel_network_merge_split PROPERTIES
            WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}"
            TIMEOUT 120
            LABELS "channel;hydraulics;network;reference"
        )
    endif()

    if(STACI_BUILD_OPTIMIZERS)
        set(STACI_CALIBRATE_TEST_DIR "${CMAKE_CURRENT_BINARY_DIR}/optimizer-tests/calibrate")
        set(STACI_SPLIT_TEST_DIR "${CMAKE_CURRENT_BINARY_DIR}/optimizer-tests/split")
        file(MAKE_DIRECTORY "${STACI_CALIBRATE_TEST_DIR}" "${STACI_SPLIT_TEST_DIR}")
        configure_file(
            "${PROJECT_SOURCE_DIR}/tests/staci_calibrate_settings.xml.in"
            "${STACI_CALIBRATE_TEST_DIR}/staci_calibrate_settings.xml"
            @ONLY
        )
        configure_file(
            "${PROJECT_SOURCE_DIR}/tests/calibrate_targets.csv"
            "${STACI_CALIBRATE_TEST_DIR}/calibrate_targets.csv"
            COPYONLY
        )
        configure_file(
            "${PROJECT_SOURCE_DIR}/tests/anytown_1med.spr"
            "${STACI_CALIBRATE_TEST_DIR}/calibrate_network_0.spr"
            COPYONLY
        )
        configure_file(
            "${PROJECT_SOURCE_DIR}/tests/staci_split_settings.xml.in"
            "${STACI_SPLIT_TEST_DIR}/staci_split_settings.xml"
            @ONLY
        )
        configure_file(
            "${PROJECT_SOURCE_DIR}/tests/LOV-LOVOTV-2-input_mod.spr"
            "${STACI_SPLIT_TEST_DIR}/split-network.spr"
            COPYONLY
        )

        add_test(NAME pagmo_calibrate_small_network
            COMMAND $<TARGET_FILE:staci_calibrate> --seed 12345
        )
        set_tests_properties(pagmo_calibrate_small_network PROPERTIES
            WORKING_DIRECTORY "${STACI_CALIBRATE_TEST_DIR}"
            PASS_REGULAR_EXPRESSION "Optimization finished"
            TIMEOUT 120
        )

        add_test(NAME pagmo_split_large_network
            COMMAND $<TARGET_FILE:staci_split> --seed 12345
        )
        set_tests_properties(pagmo_split_large_network PROPERTIES
            WORKING_DIRECTORY "${STACI_SPLIT_TEST_DIR}"
            PASS_REGULAR_EXPRESSION "# of pipes : 2479"
            TIMEOUT 300
        )
    endif()

    add_executable(staci_epanet_document_test
        "${PROJECT_SOURCE_DIR}/tests/test_epanet_document.cpp"
        "${PROJECT_SOURCE_DIR}/src/epanet_document.cpp"
    )
    target_compile_features(staci_epanet_document_test PRIVATE cxx_std_17)
    set_target_properties(staci_epanet_document_test PROPERTIES CXX_EXTENSIONS OFF)
    target_include_directories(staci_epanet_document_test PRIVATE
        "${PROJECT_SOURCE_DIR}/include/staci"
    )

    add_test(NAME epanet_document_associations
        COMMAND $<TARGET_FILE:staci_epanet_document_test>
                "${PROJECT_SOURCE_DIR}/tests/epanet_metadata_roundtrip.inp"
    )

    add_executable(staci_epanet_node_metadata_test
        "${PROJECT_SOURCE_DIR}/tests/test_epanet_node_metadata.cpp"
        "${PROJECT_SOURCE_DIR}/src/Csomopont.cpp"
        "${PROJECT_SOURCE_DIR}/src/Agelem.cpp"
        "${PROJECT_SOURCE_DIR}/src/Cso.cpp"
        "${PROJECT_SOURCE_DIR}/src/EpanetPowerPump.cpp"
        "${PROJECT_SOURCE_DIR}/src/JelleggorbesFojtas.cpp"
        "${PROJECT_SOURCE_DIR}/src/EpanetValve.cpp"
        "${PROJECT_SOURCE_DIR}/src/KonstNyomas.cpp"
        "${PROJECT_SOURCE_DIR}/src/Szivattyu.cpp"
        "${PROJECT_SOURCE_DIR}/src/lubksb.cpp"
        "${PROJECT_SOURCE_DIR}/src/ludcmp.cpp"
        "${PROJECT_SOURCE_DIR}/src/epanet_document.cpp"
        "${PROJECT_SOURCE_DIR}/src/epanet_writer.cpp"
    )
    target_compile_features(staci_epanet_node_metadata_test PRIVATE cxx_std_17)
    set_target_properties(staci_epanet_node_metadata_test PROPERTIES CXX_EXTENSIONS OFF)
    target_include_directories(staci_epanet_node_metadata_test PRIVATE
        "${PROJECT_SOURCE_DIR}/include/staci"
    )

    if(MSVC)
        target_compile_definitions(staci_epanet_node_metadata_test PRIVATE _USE_MATH_DEFINES)
    endif()

    add_test(NAME epanet_node_metadata_storage_and_export
        COMMAND $<TARGET_FILE:staci_epanet_node_metadata_test>
                "${CMAKE_CURRENT_BINARY_DIR}/epanet-node-metadata-native.inp"
    )
    set_tests_properties(epanet_node_metadata_storage_and_export PROPERTIES
        FAIL_REGULAR_EXPRESSION "TCV-1.*omitted;TCV-1.*no lossless EPANET mapping"
    )

    add_test(NAME epanet_demand_metadata_import
        COMMAND $<TARGET_FILE:${PROJECT_NAME}> -g
                "${PROJECT_SOURCE_DIR}/tests/epanet_node_metadata.inp"
                -e J1 -p demand
    )
    set_tests_properties(epanet_demand_metadata_import PROPERTIES
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
        PASS_REGULAR_EXPRESSION "preserved demand components: 3"
    )

    add_test(NAME epanet_initial_quality_metadata_import
        COMMAND $<TARGET_FILE:${PROJECT_NAME}> -g
                "${PROJECT_SOURCE_DIR}/tests/epanet_node_metadata.inp"
                -e J1 -p demand
    )
    set_tests_properties(epanet_initial_quality_metadata_import PROPERTIES
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
        PASS_REGULAR_EXPRESSION "preserved initial quality values: 2"
    )

    add_test(NAME epanet_demand_metadata_snapshot
        COMMAND $<TARGET_FILE:${PROJECT_NAME}> -g
                "${PROJECT_SOURCE_DIR}/tests/epanet_node_metadata.inp"
                -e J1 -p demand
    )
    set_tests_properties(epanet_demand_metadata_snapshot PROPERTIES
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
        PASS_REGULAR_EXPRESSION "value       : 38.88"
    )

    add_test(NAME epanet_reservoir_head_pattern_metadata
        COMMAND $<TARGET_FILE:${PROJECT_NAME}> -g
                "${PROJECT_SOURCE_DIR}/tests/epanet_eps_smoke.inp"
                -e EPANET_RESERVOIR_R1 -p head
    )

    add_test(NAME epanet_pipe_minor_loss_import
        COMMAND $<TARGET_FILE:${PROJECT_NAME}> -g
                "${PROJECT_SOURCE_DIR}/tests/epanet_node_metadata.inp"
                -e P1 -p minor_loss
    )
    set_tests_properties(epanet_pipe_minor_loss_import PROPERTIES
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
        PASS_REGULAR_EXPRESSION "value       : 2.5"
    )

    add_test(NAME epanet_pipe_status_override
        COMMAND $<TARGET_FILE:${PROJECT_NAME}> -g
                "${PROJECT_SOURCE_DIR}/tests/epanet_node_metadata.inp"
                -e P1 -p status
    )
    set_tests_properties(epanet_pipe_status_override PROPERTIES
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
        PASS_REGULAR_EXPRESSION "value       : 0"
    )

    add_test(NAME epanet_pipe_check_valve_import
        COMMAND $<TARGET_FILE:${PROJECT_NAME}> -g
                "${PROJECT_SOURCE_DIR}/tests/epanet_node_metadata.inp"
                -e P2 -p check_valve
    )
    set_tests_properties(epanet_pipe_check_valve_import PROPERTIES
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
        PASS_REGULAR_EXPRESSION "value       : 1"
    )

    add_test(NAME epanet_tcv_setting_import
        COMMAND $<TARGET_FILE:${PROJECT_NAME}> -g
                "${PROJECT_SOURCE_DIR}/tests/epanet_tcv.inp"
                -e TCV1 -p tcv_setting
    )
    set_tests_properties(epanet_tcv_setting_import PROPERTIES
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
        PASS_REGULAR_EXPRESSION "value       : 2"
        FAIL_REGULAR_EXPRESSION "TCV was not imported;EPANET valve type.*has no equivalent"
    )

    add_test(NAME epanet_tcv_position_import
        COMMAND $<TARGET_FILE:${PROJECT_NAME}> -g
                "${PROJECT_SOURCE_DIR}/tests/epanet_tcv.inp"
                -e TCV1 -p position
    )
    set_tests_properties(epanet_tcv_position_import PROPERTIES
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
        PASS_REGULAR_EXPRESSION "value       : 50"
    )

    add_test(NAME epanet_tcv_minor_loss_import
        COMMAND $<TARGET_FILE:${PROJECT_NAME}> -g
                "${PROJECT_SOURCE_DIR}/tests/epanet_tcv.inp"
                -e TCV1 -p tcv_minor_loss
    )
    set_tests_properties(epanet_tcv_minor_loss_import PROPERTIES
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
        PASS_REGULAR_EXPRESSION "value       : 0.5"
    )

    add_test(NAME epanet_modify_tcv_setting
        COMMAND $<TARGET_FILE:${PROJECT_NAME}> -m
                "${PROJECT_SOURCE_DIR}/tests/epanet_tcv.inp"
                -e TCV1 -p tcv_setting -n 12
                -o "${CMAKE_CURRENT_BINARY_DIR}/epanet-tcv-modified.inp"
    )
    set_tests_properties(epanet_modify_tcv_setting PROPERTIES
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
        PASS_REGULAR_EXPRESSION "EPANET modification: wrote"
    )

    add_test(NAME epanet_modify_tcv_setting_roundtrip
        COMMAND $<TARGET_FILE:${PROJECT_NAME}> -g
                "${CMAKE_CURRENT_BINARY_DIR}/epanet-tcv-modified.inp"
                -e TCV1 -p tcv_setting
    )
    set_tests_properties(epanet_modify_tcv_setting_roundtrip PROPERTIES
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
        DEPENDS epanet_modify_tcv_setting
        PASS_REGULAR_EXPRESSION "value       : 12"
    )

    add_test(NAME epanet_modify_pipe_minor_loss
        COMMAND $<TARGET_FILE:${PROJECT_NAME}> -m
                "${PROJECT_SOURCE_DIR}/tests/epanet_node_metadata.inp"
                -e P1 -p minor_loss -n 3.75
                -o "${CMAKE_CURRENT_BINARY_DIR}/epanet-minor-loss-modified.inp"
    )
    set_tests_properties(epanet_modify_pipe_minor_loss PROPERTIES
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
        PASS_REGULAR_EXPRESSION "EPANET modification: wrote"
    )

    add_test(NAME epanet_modify_pipe_minor_loss_roundtrip
        COMMAND $<TARGET_FILE:${PROJECT_NAME}> -g
                "${CMAKE_CURRENT_BINARY_DIR}/epanet-minor-loss-modified.inp"
                -e P1 -p minor_loss
    )
    set_tests_properties(epanet_modify_pipe_minor_loss_roundtrip PROPERTIES
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
        DEPENDS epanet_modify_pipe_minor_loss
        PASS_REGULAR_EXPRESSION "value       : 3.75"
    )
    set_tests_properties(epanet_reservoir_head_pattern_metadata PROPERTIES
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
        PASS_REGULAR_EXPRESSION "preserved reservoir head patterns: 1"
    )

    add_test(NAME epanet_power_pump_speed_import
        COMMAND $<TARGET_FILE:${PROJECT_NAME}> -g
                "${PROJECT_SOURCE_DIR}/tests/epanet_pumps.inp"
                -e PWR -p base_speed
    )
    set_tests_properties(epanet_power_pump_speed_import PROPERTIES
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
        PASS_REGULAR_EXPRESSION "value       : 0.8"
    )

    add_test(NAME epanet_head_pump_metadata_import
        COMMAND $<TARGET_FILE:${PROJECT_NAME}> -g
                "${PROJECT_SOURCE_DIR}/tests/epanet_pumps.inp"
                -e PHEAD -p speed_pattern_length
    )
    set_tests_properties(epanet_head_pump_metadata_import PROPERTIES
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
        PASS_REGULAR_EXPRESSION "value       : 3"
    )

    add_test(NAME epanet_one_point_head_pump_import
        COMMAND $<TARGET_FILE:${PROJECT_NAME}> -g
                "${PROJECT_SOURCE_DIR}/tests/epanet_pumps.inp"
                -e PONE -p head_curve_points
    )
    set_tests_properties(epanet_one_point_head_pump_import PROPERTIES
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
        PASS_REGULAR_EXPRESSION "value       : 1"
    )

    add_test(NAME epanet_numeric_pump_status_import
        COMMAND $<TARGET_FILE:${PROJECT_NAME}> -g
                "${PROJECT_SOURCE_DIR}/tests/epanet_pumps.inp"
                -e PONE -p speed
    )
    set_tests_properties(epanet_numeric_pump_status_import PROPERTIES
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
        PASS_REGULAR_EXPRESSION "value       : 0.9"
    )

    add_test(NAME epanet_power_pump_efficiency_import
        COMMAND $<TARGET_FILE:${PROJECT_NAME}> -g
                "${PROJECT_SOURCE_DIR}/tests/epanet_pumps.inp"
                -e PWR -p efficiency_curve_points
    )
    set_tests_properties(epanet_power_pump_efficiency_import PROPERTIES
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
        PASS_REGULAR_EXPRESSION "value       : 3"
    )

    set(STACI_PUMP_EPS_PREFIX "${CMAKE_CURRENT_BINARY_DIR}/epanet-pump-eps")
    add_test(NAME epanet_pump_speed_pattern_eps
        COMMAND $<TARGET_FILE:${PROJECT_NAME}> -z
                "${PROJECT_SOURCE_DIR}/tests/epanet_pumps.inp"
                -o "${STACI_PUMP_EPS_PREFIX}"
    )
    set_tests_properties(epanet_pump_speed_pattern_eps PROPERTIES
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
        PASS_REGULAR_EXPRESSION "3 hydraulic states, 0 failed states"
    )

    add_test(NAME epanet_pump_speed_pattern_results
        COMMAND "${CMAKE_COMMAND}"
                -DNODES_CSV=${STACI_PUMP_EPS_PREFIX}-nodes.csv
                -P "${PROJECT_SOURCE_DIR}/tests/verify_epanet_pumps.cmake"
    )
    set_tests_properties(epanet_pump_speed_pattern_results PROPERTIES
        DEPENDS epanet_pump_speed_pattern_eps
    )

    add_test(NAME epanet_inp_import
        COMMAND $<TARGET_FILE:${PROJECT_NAME}> -l
                "${PROJECT_SOURCE_DIR}/tests/epanet_smoke.inp"
    )
    set_tests_properties(epanet_inp_import PROPERTIES
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
        PASS_REGULAR_EXPRESSION "imported STACI elements: 3"
    )

    add_test(NAME epanet_export_spr
        COMMAND $<TARGET_FILE:${PROJECT_NAME}> --export-epanet
                "${PROJECT_SOURCE_DIR}/tests/anytown_1med.spr"
                -o "${CMAKE_CURRENT_BINARY_DIR}/anytown-export.inp"
    )
    set_tests_properties(epanet_export_spr PROPERTIES
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
        PASS_REGULAR_EXPRESSION "EPANET export: wrote"
    )

    add_test(NAME epanet_export_roundtrip
        COMMAND $<TARGET_FILE:${PROJECT_NAME}> -l
                "${CMAKE_CURRENT_BINARY_DIR}/anytown-export.inp"
    )
    set_tests_properties(epanet_export_roundtrip PROPERTIES
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
        DEPENDS epanet_export_spr
        PASS_REGULAR_EXPRESSION "imported STACI elements: 44"
    )

    add_test(NAME epanet_metadata_export
        COMMAND $<TARGET_FILE:${PROJECT_NAME}> --export-epanet
                "${PROJECT_SOURCE_DIR}/tests/epanet_metadata_roundtrip.inp"
                -o "${CMAKE_CURRENT_BINARY_DIR}/epanet-metadata-roundtrip.inp"
    )
    set_tests_properties(epanet_metadata_export PROPERTIES
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
    )

    add_test(NAME epanet_metadata_roundtrip
        COMMAND "${CMAKE_COMMAND}" -E compare_files
                "${PROJECT_SOURCE_DIR}/tests/epanet_metadata_roundtrip.inp"
                "${CMAKE_CURRENT_BINARY_DIR}/epanet-metadata-roundtrip.inp"
    )
    set_tests_properties(epanet_metadata_roundtrip PROPERTIES
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
        DEPENDS epanet_metadata_export
    )

    add_test(NAME epanet_modify_inp
        COMMAND $<TARGET_FILE:${PROJECT_NAME}> -m
                "${PROJECT_SOURCE_DIR}/tests/epanet_smoke.inp"
                -e Pipe1 -p diameter -n 0.2
                -o "${CMAKE_CURRENT_BINARY_DIR}/epanet-modified.inp"
    )
    set_tests_properties(epanet_modify_inp PROPERTIES
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
        PASS_REGULAR_EXPRESSION "EPANET modification: wrote"
    )

    add_test(NAME epanet_modify_roundtrip
        COMMAND $<TARGET_FILE:${PROJECT_NAME}> -g
                "${CMAKE_CURRENT_BINARY_DIR}/epanet-modified.inp"
                -e Pipe1 -p diameter
    )
    set_tests_properties(epanet_modify_roundtrip PROPERTIES
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
        DEPENDS epanet_modify_inp
        PASS_REGULAR_EXPRESSION "value       : 0.2"
    )

    add_test(NAME epanet_modify_patterned_demand
        COMMAND $<TARGET_FILE:${PROJECT_NAME}> -m
                "${PROJECT_SOURCE_DIR}/tests/epanet_smoke.inp"
                -e J1 -p demand -n 7.2
                -o "${CMAKE_CURRENT_BINARY_DIR}/epanet-demand-modified.inp"
    )
    set_tests_properties(epanet_modify_patterned_demand PROPERTIES
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
        PASS_REGULAR_EXPRESSION "EPANET modification: wrote"
    )

    add_test(NAME epanet_modify_patterned_demand_roundtrip
        COMMAND $<TARGET_FILE:${PROJECT_NAME}> -g
                "${CMAKE_CURRENT_BINARY_DIR}/epanet-demand-modified.inp"
                -e J1 -p demand
    )
    set_tests_properties(epanet_modify_patterned_demand_roundtrip PROPERTIES
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
        DEPENDS epanet_modify_patterned_demand
        PASS_REGULAR_EXPRESSION "value       : 7.2"
    )

    add_test(NAME epanet_extended_period_simulation
        COMMAND $<TARGET_FILE:${PROJECT_NAME}> --epanet-eps
                "${PROJECT_SOURCE_DIR}/tests/epanet_eps_smoke.inp"
                -o "${CMAKE_CURRENT_BINARY_DIR}/epanet-eps-result"
    )
    set_tests_properties(epanet_extended_period_simulation PROPERTIES
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
        PASS_REGULAR_EXPRESSION "EPANET EPS complete: 3 hydraulic states, 0 failed states"
    )

    add_test(NAME epanet_extended_period_results
        COMMAND "${CMAKE_COMMAND}"
                -DRESULT_PREFIX=${CMAKE_CURRENT_BINARY_DIR}/epanet-eps-result
                -DEXPECT_HDF5=${STACI_HAS_HDF5}
                -DH5DUMP_EXECUTABLE=${STACI_H5DUMP_EXECUTABLE}
                -P "${PROJECT_SOURCE_DIR}/tests/verify_epanet_eps.cmake"
    )
    set_tests_properties(epanet_extended_period_results PROPERTIES
        DEPENDS epanet_extended_period_simulation
    )

    add_test(NAME epanet_simple_controls_simulation
        COMMAND $<TARGET_FILE:${PROJECT_NAME}> --epanet-eps
                "${PROJECT_SOURCE_DIR}/tests/epanet_controls.inp"
                -o "${CMAKE_CURRENT_BINARY_DIR}/epanet-controls-result"
    )
    set_tests_properties(epanet_simple_controls_simulation PROPERTIES
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
        PASS_REGULAR_EXPRESSION "EPANET EPS complete: 33 hydraulic states, 0 failed states"
    )

    add_test(NAME epanet_simple_controls_results
        COMMAND "${CMAKE_COMMAND}"
                -DRESULT_PREFIX=${CMAKE_CURRENT_BINARY_DIR}/epanet-controls-result
                -P "${PROJECT_SOURCE_DIR}/tests/verify_epanet_controls.cmake"
    )
    set_tests_properties(epanet_simple_controls_results PROPERTIES
        DEPENDS epanet_simple_controls_simulation
    )

    add_test(NAME epanet_rule_controls_simulation
        COMMAND $<TARGET_FILE:${PROJECT_NAME}> --epanet-eps
                "${PROJECT_SOURCE_DIR}/tests/epanet_rules.inp"
                -o "${CMAKE_CURRENT_BINARY_DIR}/epanet-rules-result"
    )
    set_tests_properties(epanet_rule_controls_simulation PROPERTIES
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
        PASS_REGULAR_EXPRESSION "EPANET EPS complete: 10 hydraulic states, 0 failed states"
    )

    add_test(NAME epanet_rule_controls_results
        COMMAND "${CMAKE_COMMAND}"
                -DRESULT_PREFIX=${CMAKE_CURRENT_BINARY_DIR}/epanet-rules-result
                -P "${PROJECT_SOURCE_DIR}/tests/verify_epanet_rules.cmake"
    )
    set_tests_properties(epanet_rule_controls_results PROPERTIES
        DEPENDS epanet_rule_controls_simulation
    )

    add_test(NAME epanet_volume_curve_simulation
        COMMAND $<TARGET_FILE:${PROJECT_NAME}> --epanet-eps
                "${PROJECT_SOURCE_DIR}/tests/epanet_volume_curve.inp"
                -o "${CMAKE_CURRENT_BINARY_DIR}/epanet-volume-curve-result"
    )
    set_tests_properties(epanet_volume_curve_simulation PROPERTIES
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
        PASS_REGULAR_EXPRESSION "EPANET EPS complete: 5 hydraulic states, 0 failed states"
    )

    add_test(NAME epanet_volume_curve_results
        COMMAND "${CMAKE_COMMAND}"
                -DRESULT_PREFIX=${CMAKE_CURRENT_BINARY_DIR}/epanet-volume-curve-result
                -P "${PROJECT_SOURCE_DIR}/tests/verify_epanet_volume_curve.cmake"
    )
    set_tests_properties(epanet_volume_curve_results PROPERTIES
        DEPENDS epanet_volume_curve_simulation
    )

    add_test(NAME epanet_tcv_controls_simulation
        COMMAND $<TARGET_FILE:${PROJECT_NAME}> --epanet-eps
                "${PROJECT_SOURCE_DIR}/tests/epanet_tcv.inp"
                -o "${CMAKE_CURRENT_BINARY_DIR}/epanet-tcv-result"
    )
    set_tests_properties(epanet_tcv_controls_simulation PROPERTIES
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
        PASS_REGULAR_EXPRESSION "EPANET EPS complete: 4 hydraulic states, 0 failed states"
    )

    add_test(NAME epanet_tcv_controls_results
        COMMAND "${CMAKE_COMMAND}"
                -DRESULT_PREFIX=${CMAKE_CURRENT_BINARY_DIR}/epanet-tcv-result
                -P "${PROJECT_SOURCE_DIR}/tests/verify_epanet_tcv.cmake"
    )
    set_tests_properties(epanet_tcv_controls_results PROPERTIES
        DEPENDS epanet_tcv_controls_simulation
    )
endif()

message(STATUS "Build type: ${CMAKE_BUILD_TYPE}")

if(BUILD_TESTING)
    add_executable(staci_flushing_plan_test tests/test_flushing_plan.cpp)
    target_link_libraries(staci_flushing_plan_test PRIVATE staci_core)
    add_test(NAME flushing_plan COMMAND staci_flushing_plan_test)
    add_executable(staci_hydrant_test tests/test_hydrant_outlet.cpp)
    target_link_libraries(staci_hydrant_test PRIVATE staci_core)
    add_test(NAME flushing_outlet_law COMMAND staci_hydrant_test)
    find_package(Python3 COMPONENTS Interpreter REQUIRED)
    if(STACI_BUILD_OPTIMIZERS)
        add_executable(staci_calibration_state_test tests/test_calibration_state.cpp)
        target_link_libraries(staci_calibration_state_test PRIVATE
            staci_core Pagmo::pagmo nlohmann_json::nlohmann_json)
        add_test(NAME calibration_state_and_measurements
            COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/test_calibration_regression.py"
                --binary $<TARGET_FILE:staci_calibrate>
                --state-test $<TARGET_FILE:staci_calibration_state_test>)
        set_tests_properties(calibration_state_and_measurements PROPERTIES
            LABELS "calibration;integration" TIMEOUT 180)
        add_test(NAME calibration_anytown_example
            COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/test_calibration_example.py"
                --binary $<TARGET_FILE:staci_calibrate>
                --staci $<TARGET_FILE:staci>
                --example "${PROJECT_SOURCE_DIR}/examples/calibration/anytown")
        set_tests_properties(calibration_anytown_example PROPERTIES
            LABELS "calibration;example;integration" TIMEOUT 180)
        add_test(NAME split_topology_only
            COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/test_split_topology.py"
                --split $<TARGET_FILE:staci_split> --staci $<TARGET_FILE:staci>)
        set_tests_properties(split_topology_only PROPERTIES
            LABELS "split;topology;integration" TIMEOUT 120)
        add_test(NAME solver_options
            COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/test_solver_options.py"
                --staci $<TARGET_FILE:staci> --split $<TARGET_FILE:staci_split>
                --calibrate $<TARGET_FILE:staci_calibrate> --flush $<TARGET_FILE:staci_flush>
                --input "${PROJECT_SOURCE_DIR}/tests/ky16.inp")
        set_tests_properties(solver_options PROPERTIES
            LABELS "cli;hydraulics;convergence;integration" TIMEOUT 780)
        add_test(NAME application_diagnostics
            COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/test_application_diagnostics.py"
                --staci $<TARGET_FILE:staci> --split $<TARGET_FILE:staci_split>
                --calibrate $<TARGET_FILE:staci_calibrate> --flush $<TARGET_FILE:staci_flush>)
        set_tests_properties(application_diagnostics PROPERTIES
            LABELS "cli;diagnostics;gui;integration" TIMEOUT 180)
        add_test(NAME json_auxiliary_inputs
            COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/test_json_inputs.py"
                --staci $<TARGET_FILE:staci> --split $<TARGET_FILE:staci_split>
                --calibrate $<TARGET_FILE:staci_calibrate>)
        set_tests_properties(json_auxiliary_inputs PROPERTIES
            LABELS "cli;json;integration" TIMEOUT 240)
        set(_pressure_anchor_reference_args "")
        if(STACI_EPANET_LIBRARY)
            list(APPEND _pressure_anchor_reference_args
                --reference-library "${STACI_EPANET_LIBRARY}")
        endif()
        add_test(NAME pressure_anchor_all_modules
            COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/test_pressure_anchor_modules.py"
                --staci $<TARGET_FILE:staci> --split $<TARGET_FILE:staci_split>
                --calibrate $<TARGET_FILE:staci_calibrate>
                ${_pressure_anchor_reference_args})
        set_tests_properties(pressure_anchor_all_modules PROPERTIES
            LABELS "epanet;hydraulics;quality;water_age;split;calibration;integration" TIMEOUT 120)
    endif()
    add_test(NAME epanet_hydraulic_diagnostics
        COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/test_epanet_diagnostics.py"
            --binary $<TARGET_FILE:staci>)
    set_tests_properties(epanet_hydraulic_diagnostics PROPERTIES
        LABELS "epanet;hydraulics;compatibility" TIMEOUT 120)
    set(STACI_EPANET_LIBRARY "" CACHE FILEPATH "Official EPANET shared library for public-network numerical comparisons")
    set(_public_reference_args --reference-only)
    if(STACI_EPANET_LIBRARY)
        list(APPEND _public_reference_args --reference-library "${STACI_EPANET_LIBRARY}" --require-reference)
    endif()
    add_test(NAME python_cli_adapter
        COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/test_cli_adapter.py"
            --binary $<TARGET_FILE:staci>)
    set_tests_properties(python_cli_adapter PROPERTIES
        LABELS "integration;python;diagnostics" TIMEOUT 60)
    add_test(NAME epanet_infeasible_valve_diagnostics
        COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/test_epanet_infeasible_valves.py"
            --binary $<TARGET_FILE:staci>)
    set_tests_properties(epanet_infeasible_valve_diagnostics PROPERTIES
        LABELS "epanet;hydraulics;diagnostics;valves" TIMEOUT 240)
    add_test(NAME public_epanet_reference
        COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/test_public_networks.py"
            --binary $<TARGET_FILE:staci> ${_public_reference_args}
            --output-dir "${CMAKE_CURRENT_BINARY_DIR}/public-network-reference-tests")
    set_tests_properties(public_epanet_reference PROPERTIES
        LABELS "epanet;hydraulics;public_networks;reference" TIMEOUT 1800 SKIP_RETURN_CODE 77)
    if(STACI_EPANET_LIBRARY)
        add_test(NAME epanet_eps_chemical_reference
            COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/test_epanet_eps_corpus.py"
                --binary $<TARGET_FILE:staci> --library "${STACI_EPANET_LIBRARY}"
                --output "${CMAKE_CURRENT_BINARY_DIR}/epanet-eps-chemical-reference"
                --only Net1,Net2,net2-cl2 --require-equivalence)
        set_tests_properties(epanet_eps_chemical_reference PROPERTIES
            LABELS "epanet;quality;eps;reference" TIMEOUT 120)
        add_test(NAME epanet_eps_check_valve_reference
            COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/test_epanet_eps_corpus.py"
                --binary $<TARGET_FILE:staci>
                --library "${STACI_EPANET_LIBRARY}"
                --manifest "${PROJECT_SOURCE_DIR}/tests/public_networks/manifest.json"
                --output "${CMAKE_CURRENT_BINARY_DIR}/epanet-eps-check-valve-reference"
                --only NET1cv --require-equivalence)
        set_tests_properties(epanet_eps_check_valve_reference PROPERTIES
            LABELS "epanet;hydraulics;eps;check_valve;reference" TIMEOUT 120)
    endif()
    set(_unit_reference_args)
    if(STACI_EPANET_LIBRARY)
        list(APPEND _unit_reference_args --reference-library "${STACI_EPANET_LIBRARY}")
    endif()
    add_test(NAME epanet_physical_models
        COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/test_epanet_physical_models.py"
            --binary $<TARGET_FILE:staci> ${_unit_reference_args}
            --anytown "${PROJECT_SOURCE_DIR}/tests/public_networks/wntr/wntr/tests/networks_for_testing/Anytown.inp")
    set_tests_properties(epanet_physical_models PROPERTIES
        LABELS "epanet;hydraulics;reference;pumps;physical_model" SKIP_RETURN_CODE 77 TIMEOUT 240)
    add_test(NAME epanet_reference_valves
        COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/test_epanet_valves.py"
            --binary $<TARGET_FILE:staci> ${_unit_reference_args})
    set_tests_properties(epanet_reference_valves PROPERTIES
        SKIP_RETURN_CODE 77 LABELS "epanet;reference;valves" TIMEOUT 240)
    add_test(NAME epanet_pressure_elements
        COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/test_epanet_pressure_elements.py"
            --binary $<TARGET_FILE:staci> ${_unit_reference_args})
    set_tests_properties(epanet_pressure_elements PROPERTIES
        SKIP_RETURN_CODE 77 LABELS "epanet;reference;valves;emitters;pda;hydraulics" TIMEOUT 240)
    add_test(NAME epanet_reference_units
        COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/test_epanet_reference_units.py"
            --binary $<TARGET_FILE:staci> ${_unit_reference_args})
    set_tests_properties(epanet_reference_units PROPERTIES
        LABELS "epanet;hydraulics;units;reference" TIMEOUT 120 SKIP_RETURN_CODE 77)
    add_test(NAME public_epanet_networks
        COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/test_public_networks.py"
            --binary $<TARGET_FILE:staci>
            --output-dir "${CMAKE_CURRENT_BINARY_DIR}/public-network-tests")
    set_tests_properties(public_epanet_networks PROPERTIES
        LABELS "epanet;hydraulics;public_networks;compatibility"
        TIMEOUT 1800)
    add_test(NAME static_validation
        COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/test_validate.py"
                --binary $<TARGET_FILE:staci_validate>
                --s24 "${PROJECT_SOURCE_DIR}/tests/regressions/s24_v3/S24_V3.inp")
    set_tests_properties(static_validation PROPERTIES LABELS "release;regression;validation;statistics" TIMEOUT 120)
    add_test(NAME flushing_worked_example
        COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/test_flushing_example.py"
                $<TARGET_FILE:staci_flush> "${PROJECT_SOURCE_DIR}/examples/flushing")
    set(_event_reference_args)
    if(STACI_EPANET_LIBRARY)
        list(APPEND _event_reference_args --library "${STACI_EPANET_LIBRARY}")
    endif()
    add_test(NAME epanet_event_timing
        COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/test_event_timing.py"
                --binary $<TARGET_FILE:staci> ${_event_reference_args})
    set_tests_properties(epanet_event_timing PROPERTIES LABELS "release;regression;hydraulics;epanet;eps" TIMEOUT 120)
    if(STACI_EPANET_LIBRARY)
        add_test(NAME quality_general_epanet
            COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/test_quality_general_epanet.py"
                    --binary $<TARGET_FILE:staci> --library "${STACI_EPANET_LIBRARY}"
                    --output "${CMAKE_CURRENT_BINARY_DIR}/quality-general-epanet-summary.json")
        set_tests_properties(quality_general_epanet PROPERTIES LABELS "release;regression;quality;epanet;reference" TIMEOUT 600)
    endif()
    add_test(NAME quality_equilibrium
        COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/test_quality_equilibrium.py"
                $<TARGET_FILE:staci>)
    set_tests_properties(quality_equilibrium PROPERTIES LABELS "release;regression;quality;multispecies;equilibrium" TIMEOUT 180)
    add_test(NAME quality_general
        COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/test_quality_general.py"
                --binary $<TARGET_FILE:staci> --validator $<TARGET_FILE:staci_quality_validate>
                --source "${PROJECT_SOURCE_DIR}")
    set_tests_properties(quality_general PROPERTIES LABELS "release;regression;quality;multispecies" TIMEOUT 180)
    add_test(NAME quality_transport_cache
        COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/test_quality_transport_cache.py"
                --binary $<TARGET_FILE:staci>)
    set_tests_properties(quality_transport_cache PROPERTIES LABELS "release;regression;quality;eps" TIMEOUT 120)
    add_test(NAME rule_numeric_tolerance
        COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/test_rule_numeric_tolerance.py"
                --binary $<TARGET_FILE:staci>)
    set_tests_properties(rule_numeric_tolerance PROPERTIES LABELS "release;regression;hydraulics;epanet;rules" TIMEOUT 120)
    add_test(NAME pump_initial_status
        COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/test_pump_initial_status.py"
                --binary $<TARGET_FILE:staci>)
    set_tests_properties(pump_initial_status PROPERTIES LABELS "release;regression;hydraulics;epanet;pumps" TIMEOUT 120)
    add_test(NAME valve_control_alias
        COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/test_valve_control_alias.py"
                --binary $<TARGET_FILE:staci>)
    set_tests_properties(valve_control_alias PROPERTIES LABELS "release;regression;hydraulics;epanet;valves" TIMEOUT 120)
    add_test(NAME isolated_hydraulics
        COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/test_isolated_hydraulics.py"
                --binary $<TARGET_FILE:staci>)
    set_tests_properties(isolated_hydraulics PROPERTIES LABELS "release;regression;hydraulics" TIMEOUT 180)
    add_test(NAME quality_control
        COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/test_quality_control.py" --binary $<TARGET_FILE:staci>)
    add_test(NAME s24_v3_quality_control
        COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/test_quality_control.py"
                --binary $<TARGET_FILE:staci> --s24 "${PROJECT_SOURCE_DIR}/tests/regressions/s24_v3/S24_V3.inp")
    set_tests_properties(quality_control s24_v3_quality_control PROPERTIES LABELS "quality;json;release;regression" TIMEOUT 400)
    add_test(NAME age_modes
        COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/test_age_modes.py" --binary $<TARGET_FILE:staci>)
    add_test(NAME s24_v3_age
        COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/test_age_modes.py"
                --binary $<TARGET_FILE:staci> --s24 "${PROJECT_SOURCE_DIR}/tests/regressions/s24_v3/S24_V3.inp")
    set_tests_properties(age_modes s24_v3_age PROPERTIES LABELS "quality;water_age;release;regression" TIMEOUT 400)
    add_test(NAME tracer_modes
        COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/test_tracer_modes.py"
                --binary $<TARGET_FILE:staci>)
    add_test(NAME s24_v3_tracer
        COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/test_tracer_modes.py"
                --binary $<TARGET_FILE:staci> --s24 "${PROJECT_SOURCE_DIR}/tests/regressions/s24_v3/S24_V3.inp")
    set_tests_properties(tracer_modes s24_v3_tracer PROPERTIES LABELS "quality;tracer;release;regression" TIMEOUT 400)
    add_test(NAME s24_v3_hydraulics
        COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/test_s24_v3.py"
                --mode hydraulics --binary $<TARGET_FILE:staci>)
    set_tests_properties(s24_v3_hydraulics PROPERTIES LABELS "release;regression;s24_v3;hydraulics" TIMEOUT 180)
    add_test(NAME s24_v3_flushing
        COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/test_s24_v3.py"
                --mode flushing --binary $<TARGET_FILE:staci_flush>)
    set_tests_properties(s24_v3_flushing PROPERTIES LABELS "release;regression;s24_v3;flushing" TIMEOUT 300)
    if(STACI_BUILD_OPTIMIZERS)
        add_test(NAME suite_isolation
            COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/test_suite_isolation.py"
                    --staci $<TARGET_FILE:staci> --split $<TARGET_FILE:staci_split>
                    --calibrate $<TARGET_FILE:staci_calibrate> --flush $<TARGET_FILE:staci_flush>)
        set_tests_properties(suite_isolation PROPERTIES LABELS "release;regression;hydraulics;calibration;flushing" TIMEOUT 300)
        add_test(NAME s24_v3_calibration
            COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/test_s24_v3.py"
                    --mode calibration --binary $<TARGET_FILE:staci_calibrate>)
        set_tests_properties(s24_v3_calibration PROPERTIES LABELS "release;regression;s24_v3;calibration" TIMEOUT 300)
        add_test(NAME split_demand_balance
            COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/test_split_demand_balance.py"
                    $<TARGET_FILE:staci_split>)
        set_tests_properties(split_demand_balance PROPERTIES LABELS "release;regression;partition" TIMEOUT 120)
        add_test(NAME split_cut_modes
            COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/test_split_cut_modes.py"
                    $<TARGET_FILE:staci_split>)
        set_tests_properties(split_cut_modes PROPERTIES LABELS "release;regression;partition" TIMEOUT 120)
        add_test(NAME s24_v3_partition
            COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/test_s24_v3.py"
                    --mode partition --binary $<TARGET_FILE:staci_split>)
        set_tests_properties(s24_v3_partition PROPERTIES LABELS "release;regression;s24_v3;partition" TIMEOUT 300)
    endif()
    add_test(NAME flushing_valves
        COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/test_flushing_valves.py"
                $<TARGET_FILE:staci_flush>)
    add_test(NAME flushing_scenarios
        COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/test_flushing.py"
                $<TARGET_FILE:staci_flush> "${PROJECT_SOURCE_DIR}/tests/flushing_smoke.inp")
endif()

# All entry points and solver consumers use the same diagnostic boundary.
get_property(STACI_ALL_TARGETS DIRECTORY PROPERTY BUILDSYSTEM_TARGETS)
foreach(staci_target IN LISTS STACI_ALL_TARGETS)
    if(NOT staci_target STREQUAL "staci_diagnostics")
        get_target_property(staci_type ${staci_target} TYPE)
        if(staci_type STREQUAL "EXECUTABLE" OR staci_type STREQUAL "STATIC_LIBRARY")
            target_link_libraries(${staci_target} PRIVATE staci_diagnostics)
        endif()
    endif()
endforeach()

if(BUILD_TESTING AND Python3_EXECUTABLE)
    add_test(NAME quality_temporal COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_quality_temporal.py" --binary $<TARGET_FILE:staci>)
    set_tests_properties(quality_temporal PROPERTIES LABELS "quality;temporal" TIMEOUT 120)
endif()

if(BUILD_TESTING AND Python3_EXECUTABLE)
    add_test(NAME quality_chains COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_quality_chains.py" --binary $<TARGET_FILE:staci>)
    set_tests_properties(quality_chains PROPERTIES LABELS "quality;regression;release" TIMEOUT 180)
    add_test(NAME quality_spatial COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_quality_spatial.py" --binary $<TARGET_FILE:staci>)
    set_tests_properties(quality_spatial PROPERTIES LABELS "quality;spatial" TIMEOUT 120)
endif()

if(BUILD_TESTING AND Python3_EXECUTABLE)
    add_test(NAME quality_accuracy COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_quality_accuracy.py" --binary $<TARGET_FILE:staci> --validator $<TARGET_FILE:staci_quality_validate>)
    set_tests_properties(quality_accuracy PROPERTIES LABELS "quality;validation" TIMEOUT 120)
endif()

if(BUILD_TESTING)
  add_executable(staci_flux_ledger_test tests/test_quality_flux_ledger.cpp)
  target_include_directories(staci_flux_ledger_test PRIVATE include/staci)
  target_link_libraries(staci_flux_ledger_test PRIVATE Eigen3::Eigen)
  target_compile_options(staci_flux_ledger_test PRIVATE
    $<$<CXX_COMPILER_ID:AppleClang,Clang,GNU>:-UNDEBUG>
    $<$<CXX_COMPILER_ID:MSVC>:/UNDEBUG>)
  add_test(NAME quality_flux_ledger COMMAND staci_flux_ledger_test)
endif()

if(BUILD_TESTING AND Python3_EXECUTABLE)
  add_test(NAME quality_components COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_quality_components.py" --binary $<TARGET_FILE:staci>)
  set_tests_properties(quality_components PROPERTIES LABELS "quality;temporal;regression;release" TIMEOUT 180)
  add_test(NAME quality_pipe_local COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_quality_pipe_local.py" --binary $<TARGET_FILE:staci>)
  set_tests_properties(quality_pipe_local PROPERTIES LABELS "quality;temporal" TIMEOUT 180)
endif()

if(BUILD_TESTING AND Python3_EXECUTABLE)
    add_test(NAME quality_examples
        COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/test_quality_examples.py"
                --validator $<TARGET_FILE:staci_quality_validate> --source-dir "${PROJECT_SOURCE_DIR}")
    set_tests_properties(quality_examples PROPERTIES LABELS "quality;validation;release" TIMEOUT 120)
endif()
