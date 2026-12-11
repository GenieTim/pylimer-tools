# load the amgcl library (header-only, Boost-free mode)
include(FetchContent)
message(STATUS "Using FetchContent to load amgcl")

FetchContent_Declare(
        amgcl
        GIT_REPOSITORY https://github.com/ddemidov/amgcl.git
        GIT_TAG 1.4.4
        GIT_SHALLOW TRUE
        GIT_SUBMODULES ""
)

FetchContent_GetProperties(amgcl)
if (NOT amgcl_POPULATED)
    cmake_policy(SET CMP0169 OLD)
    FetchContent_Populate(amgcl)
endif ()

set(amgcl_INCLUDE_DIRS "${amgcl_SOURCE_DIR}")

if (NOT TARGET amgcl)
    add_library(amgcl INTERFACE)
    target_include_directories(amgcl SYSTEM INTERFACE "${amgcl_SOURCE_DIR}")
    target_compile_definitions(amgcl INTERFACE AMGCL_NO_BOOST)
endif ()
