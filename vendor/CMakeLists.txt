# Install (incl. download) dependencies where applicable

# Included by the root, the library and the tests, each of which can be the first
include_guard(DIRECTORY)

if (NOT DEFINED vendor_suffix)
    set(vendor_suffix "")
endif ()

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_LIST_DIR}/cmake-modules")
list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_LIST_DIR}")

include(${CMAKE_CURRENT_LIST_DIR}/myCompilerDefaultFlags.cmake)

include(${CMAKE_CURRENT_LIST_DIR}/vendorForwardArgs.cmake)

include(${CMAKE_CURRENT_LIST_DIR}/openmp.CMakeLists.cmake)
include(${CMAKE_CURRENT_LIST_DIR}/compression.CMakeLists.cmake)
# include(${CMAKE_CURRENT_LIST_DIR}/cppNumericalSolvers.CMakeLists.cmake)
include(${CMAKE_CURRENT_LIST_DIR}/nlopt.CMakeLists.cmake)
include(${CMAKE_CURRENT_LIST_DIR}/eigen.CMakeLists.cmake)
include(${CMAKE_CURRENT_LIST_DIR}/cereal.CMakeLists.cmake)
include(${CMAKE_CURRENT_LIST_DIR}/spectra.CMakeLists.cmake)
include(${CMAKE_CURRENT_LIST_DIR}/amgcl.CMakeLists.cmake)
include(${CMAKE_CURRENT_LIST_DIR}/fast_float.CMakeLists.cmake)
