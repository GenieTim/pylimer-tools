# ==============================================================================
# OpenMP Configuration
# ==============================================================================
# Finds and configures OpenMP for multi-threaded parallel computation.
# On macOS with AppleClang, OpenMP is not bundled with Xcode Command Line Tools.
# Homebrew provides keg-only libomp (e.g. /opt/homebrew/opt/libomp on Apple Silicon
# or /usr/local/opt/libomp on Intel). Furthermore, system scientific libraries
# like openblas (linked via LAPACKE) are dynamically linked against Homebrew's
# libomp.dylib. If pylimer-tools links against a different libomp (such as one
# from a Homebrew LLVM installation picked up via PATH or LDFLAGS), dyld loads both
# runtime dylibs into memory, triggering fatal error:
#   "OMP: Error #15: Initializing libomp.dylib, but found libomp.dylib already initialized."
#
# This module locates Homebrew's libomp, purges any stale LLVM libomp cache entries,
# and enforces linking against the matching Homebrew libomp runtime across all targets.
# ==============================================================================

if (NOT DEFINED openmp_LOADED)
    if (WIN32)
        message(STATUS "Windows detected: OpenMP disabled")
    elseif (CODE_COVERAGE)
        message(STATUS "Code coverage enabled: OpenMP disabled")
    else ()
        # On macOS with AppleClang or Clang, locate and enforce Homebrew's libomp
        if (APPLE AND (CMAKE_CXX_COMPILER_ID MATCHES "AppleClang" OR CMAKE_CXX_COMPILER_ID MATCHES "Clang"))
            set(_macos_libomp "")

            # 1. Check OpenMP_ROOT or ENV{OpenMP_ROOT} if explicitly set and not pointing to LLVM,
            #    e.g., to a libomp that supports older macOS versions than Homebrew's
            foreach (_hint IN ITEMS "$ENV{OpenMP_ROOT}" "${OpenMP_ROOT}")
                if (_hint AND EXISTS "${_hint}/include/omp.h" AND EXISTS "${_hint}/lib/libomp.dylib")
                    if (NOT _hint MATCHES "llvm")
                        set(_macos_libomp "${_hint}")
                        break ()
                    endif ()
                endif ()
            endforeach ()

            # 2. Check brew --prefix libomp
            find_program(BREW_EXECUTABLE brew)
            if (NOT _macos_libomp AND BREW_EXECUTABLE)
                execute_process(
                    COMMAND ${BREW_EXECUTABLE} --prefix libomp
                    OUTPUT_VARIABLE _brew_libomp_prefix
                    OUTPUT_STRIP_TRAILING_WHITESPACE
                    ERROR_QUIET
                )
                if (_brew_libomp_prefix AND EXISTS "${_brew_libomp_prefix}/include/omp.h" AND EXISTS "${_brew_libomp_prefix}/lib/libomp.dylib")
                    set(_macos_libomp "${_brew_libomp_prefix}")
                endif ()
            endif ()

            # 3. Check standard Homebrew installation prefixes
            if (NOT _macos_libomp)
                foreach (_candidate IN ITEMS "/opt/homebrew/opt/libomp" "/usr/local/opt/libomp")
                    if (EXISTS "${_candidate}/include/omp.h" AND EXISTS "${_candidate}/lib/libomp.dylib")
                        set(_macos_libomp "${_candidate}")
                        break ()
                    endif ()
                endforeach ()
            endif ()

            if (_macos_libomp)
                # Purge stale cache entries if pointing to LLVM to prevent duplicate runtime errors
                if (DEFINED OpenMP_libomp_LIBRARY AND OpenMP_libomp_LIBRARY MATCHES "llvm")
                    message(STATUS "Overriding stale LLVM libomp (${OpenMP_libomp_LIBRARY}) with (${_macos_libomp})")
                    unset(OpenMP_libomp_LIBRARY CACHE)
                    unset(OpenMP_CXX_FLAGS CACHE)
                    unset(OpenMP_CXX_LIB_NAMES CACHE)
                    unset(OpenMP_C_FLAGS CACHE)
                    unset(OpenMP_C_LIB_NAMES CACHE)
                    unset(FIND_PACKAGE_MESSAGE_DETAILS_OpenMP CACHE)
                    unset(FIND_PACKAGE_MESSAGE_DETAILS_OpenMP_CXX CACHE)
                    unset(FIND_PACKAGE_MESSAGE_DETAILS_OpenMP_C CACHE)
                endif ()

                # Enforce this libomp in CMake cache
                set(OpenMP_ROOT "${_macos_libomp}" CACHE PATH "OpenMP root directory" FORCE)
                set(OpenMP_CXX_INCLUDE_DIR "${_macos_libomp}/include" CACHE PATH "OpenMP CXX include directory" FORCE)
                set(OpenMP_C_INCLUDE_DIR "${_macos_libomp}/include" CACHE PATH "OpenMP C include directory" FORCE)
                set(OpenMP_libomp_LIBRARY "${_macos_libomp}/lib/libomp.dylib" CACHE FILEPATH "OpenMP libomp library" FORCE)
                list(PREPEND CMAKE_PREFIX_PATH "${_macos_libomp}")
                message(STATUS "Using macOS libomp at: ${_macos_libomp}")
            endif ()
        endif ()

        find_package(OpenMP)
        if (OpenMP_CXX_FOUND)
            # On macOS, ensure imported targets explicitly link against the intended libomp dylib
            # so that linker search flags (-L/opt/homebrew/opt/llvm/lib) cannot redirect the link.
            if (APPLE AND _macos_libomp)
                if (TARGET OpenMP::OpenMP_CXX)
                    set_property(TARGET OpenMP::OpenMP_CXX PROPERTY
                        INTERFACE_LINK_LIBRARIES "${_macos_libomp}/lib/libomp.dylib"
                    )
                    set_property(TARGET OpenMP::OpenMP_CXX PROPERTY
                        INTERFACE_INCLUDE_DIRECTORIES "${_macos_libomp}/include"
                    )
                endif ()
                if (TARGET OpenMP::OpenMP_C)
                    set_property(TARGET OpenMP::OpenMP_C PROPERTY
                        INTERFACE_LINK_LIBRARIES "${_macos_libomp}/lib/libomp.dylib"
                    )
                    set_property(TARGET OpenMP::OpenMP_C PROPERTY
                        INTERFACE_INCLUDE_DIRECTORIES "${_macos_libomp}/include"
                    )
                endif ()
            endif ()
            message(STATUS "OpenMP found and enabled (version ${OpenMP_CXX_VERSION})")
        else ()
            message(STATUS "OpenMP not found")
        endif ()
    endif ()

    set(openmp_LOADED ON)
endif ()
