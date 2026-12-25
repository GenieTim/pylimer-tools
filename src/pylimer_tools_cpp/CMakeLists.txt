# ==============================================================================
# Pylimer Tools Core Library
# ==============================================================================
# This file defines the main C++ library with all core functionality.
# The library is linked against Python bindings and used in tests.
# ==============================================================================

cmake_minimum_required(VERSION 3.24)

# Core library definition
project(pylimer_tools_core VERSION ${CMAKE_PROJECT_VERSION} LANGUAGES CXX)

# Create the main library target
add_library(pylimer_tools 
    # Implementation files
    entities/Box.cpp
    entities/Molecule.cpp
    entities/Universe.cpp
    entities/UniverseSequence.cpp
    entities/UniverseState.cpp
    entities/EigenNeighbourList.cpp
    io/AveFileReader.cpp
    io/CompressedStream.cpp
    io/DataFileParser.cpp
    io/DataFileWriter.cpp
    io/DumpFileParser.cpp
    calc/Correlator.cpp
    calc/InternalCoordinates.cpp
    calc/NormalModeAnalyzer.cpp
    calc/UniverseStats.cpp
    topo/ActiveNetwork.cpp
    topo/CycleFinder.cpp
    topo/Decomposition.cpp
    topo/EntanglementDetector.cpp
    topo/LoopAnalysis.cpp
    topo/ResistanceDistanceAnalysis.cpp
    sim/OutputSupportingSimulation.cpp
    sim/MEHPForceEvaluator.cpp
    sim/MEHPNetwork.cpp
    sim/MEHPLinearSystemSolver.cpp
    sim/MEHPSlipLinkRelaxationSolver.cpp
    sim/MEHPNonlinearOptimizationSolver.cpp
    sim/MEHPSimulator.cpp
    sim/DPDSimulator.cpp
    sim/RouseBrownianSimulator.cpp
    utils/CrosslinkerUniverseStats.cpp
    utils/MCUniverseGenerator.cpp
    utils/SparseLDLTSolver.cpp
)

# Set target properties
set_target_properties(pylimer_tools PROPERTIES
    VERSION ${PROJECT_VERSION}
    POSITION_INDEPENDENT_CODE ON
    CXX_STANDARD 20
    CXX_STANDARD_REQUIRED ON
    CXX_EXTENSIONS OFF
)

# ==============================================================================
# Dependencies
# ==============================================================================

# Include dependency configuration
include(${CMAKE_CURRENT_SOURCE_DIR}/../../vendor/CMakeLists.txt)

# Link dependencies using modern CMake target-based approach
target_link_libraries(pylimer_tools 
    PUBLIC 
        Eigen3::Eigen
        amgcl
        fast_float
)

# Add explicit dependencies to ensure proper build order
if (TARGET nlopt)
    add_dependencies(pylimer_tools nlopt)
    target_link_libraries(pylimer_tools PUBLIC nlopt)
else ()
    target_link_libraries(pylimer_tools PUBLIC ${nlopt_LIBRARIES})
endif ()
if (TARGET cerealLib)
    add_dependencies(pylimer_tools cerealLib)
endif ()
if (TARGET Spectra)
    add_dependencies(pylimer_tools Spectra)
endif ()

# Include directories for dependencies
target_include_directories(pylimer_tools 
    SYSTEM PUBLIC
        ${nlopt_INCLUDE_DIRS}
        ${cereal_INCLUDE_DIRS}
        ${Spectra_INCLUDE_DIRS}
        ${amgcl_INCLUDE_DIRS}
        ${fast_float_INCLUDE_DIRS}
    PUBLIC
        # Make the source directory available to targets linking against this library
        ${CMAKE_CURRENT_SOURCE_DIR}
        ${CMAKE_CURRENT_SOURCE_DIR}/..
)

# ==============================================================================
# Filesystem library detection (for C++17/20 compatibility)
# ==============================================================================

# Modern approach: Check if std::filesystem is available without extra linking
include(CheckCXXSourceCompiles)

set(TEST_FILESYSTEM_CODE "
#include <filesystem>
int main() {
    std::filesystem::path p(\"/tmp\");
    return p.string().length();
}")

# First try without any additional libraries
check_cxx_source_compiles("${TEST_FILESYSTEM_CODE}" STD_FS_NO_LIB_NEEDED)

if (NOT STD_FS_NO_LIB_NEEDED AND NOT MSVC)
    # Try with stdc++fs
    set(CMAKE_REQUIRED_LIBRARIES stdc++fs)
    check_cxx_source_compiles("${TEST_FILESYSTEM_CODE}" STD_FS_NEEDS_STDCXXFS)
    
    if (NOT STD_FS_NEEDS_STDCXXFS)
        # Try with c++fs
        set(CMAKE_REQUIRED_LIBRARIES c++fs)
        check_cxx_source_compiles("${TEST_FILESYSTEM_CODE}" STD_FS_NEEDS_CXXFS)
    endif ()
    
    # Reset CMAKE_REQUIRED_LIBRARIES
    unset(CMAKE_REQUIRED_LIBRARIES)
endif ()

# Set the appropriate filesystem library
if (STD_FS_NEEDS_STDCXXFS)
    set(STD_FS_LIB stdc++fs)
    message(STATUS "Using stdc++fs for std::filesystem")
elseif (STD_FS_NEEDS_CXXFS)
    set(STD_FS_LIB c++fs)
    message(STATUS "Using c++fs for std::filesystem")
else ()
    set(STD_FS_LIB "")
    message(STATUS "std::filesystem available without additional linking")
endif ()

if (STD_FS_LIB)
    target_link_libraries(pylimer_tools PRIVATE ${STD_FS_LIB})
endif ()

# ==============================================================================
# Optional features and dependencies
# ==============================================================================

option(USE_CUDA "Enable CUDA acceleration (cuSOLVER)" OFF)

if (USE_CUDA)
    find_package(CUDAToolkit REQUIRED)
    target_link_libraries(pylimer_tools PUBLIC CUDA::cusolver CUDA::cudart)
    target_compile_definitions(pylimer_tools PUBLIC USE_CUDA)
    message(STATUS "CUDA acceleration enabled")
endif()

if (APPLE)
    find_library(ACCELERATE_FRAMEWORK Accelerate REQUIRED)
    target_link_libraries(pylimer_tools PUBLIC ${ACCELERATE_FRAMEWORK})
    target_sources(pylimer_tools PRIVATE
        calc/AccelerateSparseShiftSolve.cpp
    )
    set_source_files_properties(
        calc/AccelerateSparseShiftSolve.cpp
        sim/MEHPLinearSystemSolver.cpp
        utils/SparseLDLTSolver.cpp
        PROPERTIES SKIP_PRECOMPILE_HEADERS ON
    )
    # Route Eigen's dense products (GEMM, GEMV, ...) to Accelerate's BLAS.
    target_compile_definitions(pylimer_tools PUBLIC EIGEN_USE_BLAS)
    message(STATUS "Accelerate framework linked on Apple")
endif()

option(USE_METAL "Enable Metal acceleration on Apple Silicon" ON)

if (APPLE AND USE_METAL)
    find_library(METAL_FRAMEWORK Metal REQUIRED)
    find_library(FOUNDATION_FRAMEWORK Foundation REQUIRED)
    target_link_libraries(pylimer_tools PUBLIC ${METAL_FRAMEWORK} ${FOUNDATION_FRAMEWORK})
    target_compile_definitions(pylimer_tools PUBLIC USE_METAL)
    target_sources(pylimer_tools PRIVATE
        calc/MetalNormalModeSolver.mm
        sim/MetalDPDBackend.mm
        sim/MetalForceBalanceSolver.mm
        utils/MetalContext.mm
    )
    set_source_files_properties(
        calc/MetalNormalModeSolver.mm
        sim/MetalDPDBackend.mm
        sim/MetalForceBalanceSolver.mm
        utils/MetalContext.mm
        PROPERTIES
            SKIP_PRECOMPILE_HEADERS ON
            COMPILE_OPTIONS "-fobjc-arc"
    )
    message(STATUS "Metal acceleration enabled on Apple Silicon")
endif()

if (NOT BUILDING_WITH_PYODIDE)
    target_precompile_headers(pylimer_tools PRIVATE
        $<$<COMPILE_LANGUAGE:CXX>:<Eigen/Core>>
        $<$<COMPILE_LANGUAGE:CXX>:<vector>>
        $<$<COMPILE_LANGUAGE:CXX>:<string>>
        $<$<COMPILE_LANGUAGE:CXX>:<unordered_map>>
        $<$<COMPILE_LANGUAGE:CXX>:<map>>
        $<$<COMPILE_LANGUAGE:CXX>:<memory>>
        $<$<COMPILE_LANGUAGE:CXX>:<span>>
    )
endif ()

# Code coverage option
if (NOT DEFINED CODE_COVERAGE)
    option(CODE_COVERAGE "Collect coverage from test library" OFF)
endif ()

# LAPACK support
if (LAPACKE_FOUND AND LAPACKE_INCLUDE_DIRS)
    target_include_directories(pylimer_tools SYSTEM PUBLIC
        ${LAPACKE_INCLUDE_DIRS}
        ${CMAKE_CURRENT_SOURCE_DIR}/../../vendor/lapacke-extra)
    target_link_libraries(pylimer_tools PUBLIC ${LAPACKE_LIBRARIES})
    target_compile_definitions(pylimer_tools PUBLIC
        EIGEN_USE_LAPACKE
        HAVE_LAPACK_CONFIG_H
        LAPACK_COMPLEX_CPP
        LAPACK_DISABLE_NAN_CHECK)
    message(STATUS "LAPACKE found and linked")
elseif (LAPACKE_FOUND)
    message(WARNING "LAPACKE found but LAPACKE_INCLUDE_DIRS is empty; skipping LAPACKE compile definitions")
endif ()

# OpenMP support
if (OpenMP_CXX_FOUND AND NOT WIN32 AND NOT CODE_COVERAGE)
    target_link_libraries(pylimer_tools PUBLIC OpenMP::OpenMP_CXX)
    target_compile_definitions(pylimer_tools PUBLIC OPENMP_FOUND=1)
    message(STATUS "OpenMP enabled for pylimer_tools")
endif ()

# Optional compression support (gzip via zlib, zstd via libzstd)
if (PYLIMER_HAS_ZLIB)
    target_link_libraries(pylimer_tools PUBLIC ZLIB::ZLIB)
    target_compile_definitions(pylimer_tools PUBLIC PYLIMER_HAS_ZLIB=1)
    message(STATUS "Gzip (.gz) compression enabled for pylimer_tools")
endif ()
if (PYLIMER_HAS_ZSTD)
    target_link_libraries(pylimer_tools PUBLIC pylimer_zstd)
    target_compile_definitions(pylimer_tools PUBLIC PYLIMER_HAS_ZSTD=1)
    message(STATUS "Zstd (.zst) compression enabled for pylimer_tools")
endif ()

# ==============================================================================
# Build configuration
# ==============================================================================

# Development and debug features
if (CODE_COVERAGE)
    set(ENABLE_COVERAGE ON)
    if (CMAKE_BUILD_TYPE STREQUAL "Release")
        message(WARNING "Code coverage enabled: switching from Release to Debug build")
        set(CMAKE_BUILD_TYPE Debug)
    endif ()
    
    find_package(codecov)
    if (codecov_FOUND)
        add_coverage(pylimer_tools)
        message(STATUS "Code coverage enabled")
    else ()
        message(STATUS "Code coverage requested but codecov not found")
    endif ()
endif ()

# Memory leak analysis
if (LEAK_ANALYSIS AND NOT WIN32)
    target_compile_options(pylimer_tools PRIVATE -fno-omit-frame-pointer -fsanitize=address)
    target_link_options(pylimer_tools PRIVATE -fno-omit-frame-pointer -fsanitize=address)
    message(STATUS "Memory leak analysis enabled")
endif ()

# Apply compiler flags
if (COMMAND OUTPUT_FLAGS)
    OUTPUT_FLAGS(pylimer_tools)
endif ()

message(STATUS "Pylimer tools core library configured")
message(STATUS "Dependencies: nlopt, Eigen3, cereal, Spectra")
if (OpenMP_CXX_FOUND AND NOT WIN32 AND NOT CODE_COVERAGE)
    message(STATUS "OpenMP: enabled")
else ()
    message(STATUS "OpenMP: disabled")
endif ()
