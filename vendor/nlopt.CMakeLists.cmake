# download and build the nlopt library via FetchContent
include(FetchContent)

if (NOT DEFINED nlopt_LOADED)
    message(STATUS "Using FetchContent to load nlopt")

    set(NLOPT_GUILE OFF CACHE BOOL "Build Guile bindings" FORCE)
    set(NLOPT_OCTAVE OFF CACHE BOOL "Build Octave bindings" FORCE)
    set(NLOPT_MATLAB OFF CACHE BOOL "Build Matlab bindings" FORCE)
    set(NLOPT_SWIG OFF CACHE BOOL "Build SWIG bindings" FORCE)
    set(NLOPT_PYTHON OFF CACHE BOOL "Build Python bindings" FORCE)
    set(NLOPT_TESTS OFF CACHE BOOL "Build NLopt unit tests" FORCE)
    set(BUILD_SHARED_LIBS OFF CACHE BOOL "Build static libraries" FORCE)

    FetchContent_Declare(
        nlopt
        GIT_REPOSITORY https://github.com/stevengj/nlopt.git
        GIT_TAG v2.11.0
        GIT_SHALLOW TRUE
        EXCLUDE_FROM_ALL
    )
    FetchContent_MakeAvailable(nlopt)

    # The WebAssembly flags are part of the ABI, e.g., for the exceptions
    if (DEFINED PYLIMER_WASM_COMPILE_FLAGS)
        target_compile_options(nlopt PRIVATE ${PYLIMER_WASM_COMPILE_FLAGS})
    endif ()

    # nlopt.hpp is generated into nlopt_BINARY_DIR; nlopt.h lives in src/api.
    set(nlopt_INCLUDE_DIRS "${nlopt_BINARY_DIR}" "${nlopt_SOURCE_DIR}/src/api")
    set(nlopt_LOADED ON)
endif ()
