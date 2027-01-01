# load the fast_float library (header-only floating-point parsing)
include(FetchContent)
message(STATUS "Using FetchContent to load fast_float")

FetchContent_Declare(
        fast_float
        GIT_REPOSITORY https://github.com/fastfloat/fast_float.git
        GIT_TAG v9.0.2
        GIT_SHALLOW TRUE
        GIT_SUBMODULES ""
        # Only the headers are needed: a directory without a CMakeLists.txt
        # makes FetchContent skip fast_float's own build configuration
        SOURCE_SUBDIR headers-only
)
FetchContent_MakeAvailable(fast_float)

set(fast_float_INCLUDE_DIRS "${fast_float_SOURCE_DIR}/include")

if (NOT TARGET fast_float)
    add_library(fast_float INTERFACE)
    target_include_directories(fast_float SYSTEM INTERFACE "${fast_float_INCLUDE_DIRS}")
endif ()
