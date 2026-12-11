# load the fast_float library (header-only floating-point parsing)
include(FetchContent)
message(STATUS "Using FetchContent to load fast_float")

FetchContent_Declare(
        fast_float
        GIT_REPOSITORY https://github.com/fastfloat/fast_float.git
        GIT_TAG v8.4.0
        GIT_SHALLOW TRUE
        GIT_SUBMODULES ""
)

FetchContent_GetProperties(fast_float)
if (NOT fast_float_POPULATED)
    cmake_policy(SET CMP0169 OLD)
    FetchContent_Populate(fast_float)
endif ()

set(fast_float_INCLUDE_DIRS "${fast_float_SOURCE_DIR}/include")

if (NOT TARGET fast_float)
    add_library(fast_float INTERFACE)
    target_include_directories(fast_float SYSTEM INTERFACE "${fast_float_INCLUDE_DIRS}")
endif ()
