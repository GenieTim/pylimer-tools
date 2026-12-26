# load the amgcl library (header-only, Boost-free mode)
include(FetchContent)
message(STATUS "Using FetchContent to load amgcl")

FetchContent_Declare(
        amgcl
        GIT_REPOSITORY https://github.com/ddemidov/amgcl.git
        GIT_TAG 1.5.1
        GIT_SHALLOW TRUE
        GIT_SUBMODULES ""
        # Only the headers are needed: a directory without a CMakeLists.txt
        # makes FetchContent skip amgcl's own build configuration
        SOURCE_SUBDIR headers-only
)
FetchContent_MakeAvailable(amgcl)

set(amgcl_INCLUDE_DIRS "${amgcl_SOURCE_DIR}")

if (NOT TARGET amgcl)
    add_library(amgcl INTERFACE)
    target_include_directories(amgcl SYSTEM INTERFACE "${amgcl_SOURCE_DIR}")
    target_compile_definitions(amgcl INTERFACE AMGCL_NO_BOOST)
endif ()
