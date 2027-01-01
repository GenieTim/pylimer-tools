cmake_minimum_required(VERSION 3.30)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

project(pylimer_tests LANGUAGES CXX C)

if (APPLE)
    enable_language(OBJCXX)
endif ()

# specify the C++ standard
set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED True)

include(${CMAKE_CURRENT_SOURCE_DIR}/../vendor/CMakeLists.txt)

if (NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Debug)
endif ()

option(CODE_COVERAGE "Collect coverage from test library" OFF)
option(LEAK_ANALYSIS "Check for memory leaks in the test" OFF)
option(WITH_ERROR "Throw errors when compiling" OFF)

# load test package
Include(FetchContent)

FetchContent_Declare(
        Catch2
        GIT_REPOSITORY https://github.com/catchorg/Catch2.git
        GIT_TAG v3.16.1
)

FetchContent_MakeAvailable(Catch2)

# set after loading Catch2, such that it is not compiled with these flags
if (NOT MSVC)
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -g -pedantic")

    if (WITH_ERROR)
        set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Werror -Wctor-dtor-privacy -Wdisabled-optimization -Wformat=2 -Winit-self -Wmissing-declarations -Wmissing-include-dirs -Woverloaded-virtual -Wredundant-decls -Wshadow -Wstrict-overflow=5 -Wswitch-default -Wundef -Wno-unused -Weffc++") # -Wsign-conversion
    else ()
        #-pedantic -Wall -Wextra -Wcast-align -Wcast-qual -Wctor-dtor-privacy -Wdisabled-optimization -Wformat=2 -Winit-self -Wmissing-declarations -Wmissing-include-dirs -Wold-style-cast -Woverloaded-virtual -Wredundant-decls -Wshadow -Wsign-promo -Wstrict-overflow=5 -Wswitch-default -Wundef -Wno-unused
        set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -g -Weffc++") # -Wsign-conversion
    endif ()

    if (CMAKE_COMPILER_IS_GNUCXX)
        set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS}")
        set(CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG}")
        # memory leak analysis:
        # set (CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} -fno-omit-frame-pointer -fsanitize=address")
        # set (CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -fno-omit-frame-pointer -fsanitize=address -fsanitize=leak")
        # set (CMAKE_LINKER_FLAGS_DEBUG "${CMAKE_LINKER_FLAGS_DEBUG} -fno-omit-frame-pointer -fsanitize=address")
        # set (CMAKE_LINKER_FLAGS "${CMAKE_LINKER_FLAGS} -fno-omit-frame-pointer -fsanitize=address -fsanitize=leak")
        set(CMAKE_CXX_FLAGS_RELEASE "${CMAKE_CXX_FLAGS_RELEASE} -O3 -g")
    endif ()
endif ()

add_compile_definitions(PYLIMER_TEST_FIXTURES_DIR="${CMAKE_CURRENT_LIST_DIR}/pylimer_tools/fixtures")

if (CODE_COVERAGE)
    set(ENABLE_COVERAGE ON)
    set(CODE_COVERAGE_VERBOSE ON)
    include(CodeCoverage)
    append_coverage_compiler_flags()
endif ()

# add sources & targets
if (NOT TARGET pylimer_tools)
    add_subdirectory(../src/pylimer_tools_cpp pylimer_tools.out)
endif ()

add_library(test_sources
        OBJECT
        pylimer_tools_cpp/test_dpd_metal.cpp
        pylimer_tools_cpp/test_dpd_simulator.cpp
        pylimer_tools_cpp/test_eigen_neighbourlist_benchmark.cpp
        pylimer_tools_cpp/test_force_balance.cpp
        pylimer_tools_cpp/test_force_balance2.cpp
        pylimer_tools_cpp/test_force_balance_benchmark.cpp
        pylimer_tools_cpp/test_force_relaxation.cpp
        pylimer_tools_cpp/test_generator.cpp
        pylimer_tools_cpp/test_molecule.cpp
        pylimer_tools_cpp/test_neighbourlist.cpp
        pylimer_tools_cpp/test_normal_mode_analysis.cpp
        pylimer_tools_cpp/test_normal_mode_analysis_benchmark.cpp
        pylimer_tools_cpp/test_output_supporting_simulation.cpp
        pylimer_tools_cpp/test_readers_writers.cpp
        pylimer_tools_cpp/test_readers_writers_benchmark.cpp
        pylimer_tools_cpp/test_rouse_resistance.cpp
        pylimer_tools_cpp/test_topo.cpp
        pylimer_tools_cpp/test_universe.cpp
        pylimer_tools_cpp/test_universe_storage.cpp
        pylimer_tools_cpp/test_decomposition.cpp
        pylimer_tools_cpp/test_loop_analysis.cpp
        pylimer_tools_cpp/test_metal_force_balance.cpp
        pylimer_tools_cpp/test_active_network.cpp
        pylimer_tools_cpp/test_universe_stats.cpp
        pylimer_tools_cpp/test_entities_benchmark.cpp
        pylimer_tools_cpp/test_universesequence.cpp
        # headers
        pylimer_tools_cpp/test_amg_solver.cpp
        pylimer_tools_cpp/test_extra_eigen.cpp
        pylimer_tools_cpp/test_gradient_descent_benchmark.cpp
        pylimer_tools_cpp/test_atom.cpp
        pylimer_tools_cpp/test_box.cpp
        pylimer_tools_cpp/test_box_benchmark.cpp
        pylimer_tools_cpp/test_calc.cpp
        pylimer_tools_cpp/test_string_utils.cpp
        pylimer_tools_cpp/test_vector_utils.cpp
        pylimer_tools_cpp/test_vector_utils_benchmark.cpp
        pylimer_tools_cpp/test_counter.cpp
        pylimer_tools_cpp/test_utility_macros.cpp
        pylimer_tools_cpp/omp_settings_listener.cpp
)

if (APPLE AND USE_METAL)
    target_sources(test_sources PRIVATE
        pylimer_tools_cpp/MetalForceBalanceBenchmarks.mm
    )
    set_source_files_properties(
        pylimer_tools_cpp/MetalForceBalanceBenchmarks.mm
        PROPERTIES
            SKIP_PRECOMPILE_HEADERS ON
            COMPILE_OPTIONS "-fobjc-arc"
    )
endif ()

if (OpenMP_CXX_FOUND AND NOT WIN32 AND NOT CODE_COVERAGE)
    target_link_libraries(test_sources PUBLIC OpenMP::OpenMP_CXX)
    message(STATUS "OpenMP enabled for tests")
endif ()

add_dependencies(test_sources pylimer_tools)
include_directories(SYSTEM ${amgcl_INCLUDE_DIRS})
include_directories(SYSTEM ${fast_float_INCLUDE_DIRS})
include_directories(${Spectra_INCLUDE_DIRS})
include_directories(${nlopt_INCLUDE_DIRS})
include_directories(${cereal_INCLUDE_DIRS})
if (EIGEN3_INCLUDE_DIRS)
    include_directories(${EIGEN3_INCLUDE_DIRS})
    if (EXISTS "${EIGEN3_INCLUDE_DIRS}/Eigen3")
        include_directories(${EIGEN3_INCLUDE_DIRS}/Eigen3)
    endif ()
endif ()

target_link_libraries(test_sources
        PRIVATE
        pylimer_compiler_flags
        Catch2::Catch2
        pylimer_tools
        Eigen3::Eigen
        amgcl
        fast_float
)

add_executable(pylimer_tests pylimer_tools_cpp/test.cpp)

add_dependencies(pylimer_tests pylimer_tools)
add_dependencies(pylimer_tests test_sources)

target_link_libraries(pylimer_tests
        PRIVATE
        pylimer_compiler_flags
        Catch2::Catch2WithMain
        test_sources
        pylimer_tools
)

if (LEAK_ANALYSIS AND NOT MSVC)
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -fno-omit-frame-pointer -fsanitize=address")
    set(CMAKE_LINKER_FLAGS "${CMAKE_LINKER_FLAGS} -fno-omit-frame-pointer -fsanitize=address")
    target_link_libraries(test_sources
            PRIVATE
            -fsanitize=address
    )
    target_link_libraries(pylimer_tests
            PRIVATE
            -fsanitize=address
    )
endif ()

list(APPEND CMAKE_MODULE_PATH ${catch2_SOURCE_DIR}/extras)
include(CTest)
include(Catch)
catch_discover_tests(pylimer_tests
        TEST_SPEC "~[long]"
        EXTRA_ARGS --skip-benchmarks
        DISCOVERY_MODE PRE_TEST
)

# code coverage setup in the end
if (CODE_COVERAGE)
    # NOTE: we ignore the return type of the test executable here.
    # this is required for lcov to finish running.
    # Whether the tests passed or not is determined by peeking into the output log file.
    setup_target_for_coverage_lcov(
            NAME pylimer_tests-gcov
            EXECUTABLE pylimer_tests
            DEPENDENCIES pylimer_tests
            LCOV_ARGS --ignore-errors inconsistent,source,format,empty,unused
            EXECUTABLE_ARGS --skip-benchmarks --order rand --durations yes "~[long]" --reporter JUnit::out=${CMAKE_CURRENT_LIST_DIR}/../test-reports/pylimer-tests-result-junit.xml --reporter console::out=${CMAKE_CURRENT_LIST_DIR}/build/pylimer_test_output.log.txt || true
            EXCLUDE "/usr/" "/opt/homebrew/" "${CMAKE_CURRENT_LIST_DIR}/../vendor/" "${CMAKE_CURRENT_LIST_DIR}/build/_deps/" "${CMAKE_CURRENT_LIST_DIR}/_deps/" "${CMAKE_CURRENT_LIST_DIR}/../_deps/" "${CMAKE_CURRENT_LIST_DIR}/pylimer_tools_cpp/"
    )
    # BASE_DIRECTORY "${CMAKE_CURRENT_LIST_DIR}/.."
endif ()
