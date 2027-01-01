include_guard(GLOBAL)

# ==============================================================================
# Compiler Optimization and Warning Configuration
# ==============================================================================
# This file sets up modern, performance-oriented compiler flags for C++23
# with appropriate warnings and optimization levels per build type.
# ==============================================================================

# Ensure C++23 standard (redundant but explicit)
set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Set Release as default build type if not specified
if (NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Choose the type of build." FORCE)
    message(STATUS "Setting build type to 'Release' as none was specified")
endif ()

# ==============================================================================
# Base compiler flags - applied to all build types
# ==============================================================================

# Link the targets of this project to this one to compile them with the flags below.
# (add_compile_options() would apply them to the vendored dependencies, too.)
add_library(pylimer_compiler_flags INTERFACE)

# Always include debug symbols (even in Release) for better profiling/debugging
if (NOT MSVC)
    target_compile_options(pylimer_compiler_flags INTERFACE -g)
endif ()

# ==============================================================================
# Build-type specific optimizations
# ==============================================================================

# Release optimizations
if (MSVC)
    set(CMAKE_CXX_FLAGS_RELEASE "${CMAKE_CXX_FLAGS_RELEASE} /O2 /DNDEBUG")
    set(CMAKE_C_FLAGS_RELEASE "${CMAKE_C_FLAGS_RELEASE} /O2 /DNDEBUG")
else ()
    set(CMAKE_CXX_FLAGS_RELEASE "${CMAKE_CXX_FLAGS_RELEASE} -O3 -DNDEBUG -fno-math-errno")
    set(CMAKE_C_FLAGS_RELEASE "${CMAKE_C_FLAGS_RELEASE} -O3 -DNDEBUG -fno-math-errno")
endif ()

# Debug flags with comprehensive warnings
if (MSVC)
    set(CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} /Zi /Od /Wall /D_DEBUG")
else ()
    set(CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} -O0 -Wall -Wextra -Wpedantic -D_DEBUG")
endif ()

# RelWithDebInfo - optimized but with debug info (good for profiling)
if (MSVC)
    set(CMAKE_CXX_FLAGS_RELWITHDEBINFO "${CMAKE_CXX_FLAGS_RELWITHDEBINFO} /O2 /Zi /DNDEBUG")
else ()
    set(CMAKE_CXX_FLAGS_RELWITHDEBINFO "${CMAKE_CXX_FLAGS_RELWITHDEBINFO} -O3 -g -DNDEBUG -fno-math-errno")
endif ()

# ==============================================================================
# x86-64 baseline
# ==============================================================================

# Plain x86-64 has no rounding instruction, i.e., each std::nearbyint (e.g. in
# the PBC handling) would be a libm call. x86-64-v2 adds SSE4.1 (CPUs since
# ~2009). Apple's x86-64 default already includes it; an -march given by the
# user, or -march=native below, takes precedence.
if (CMAKE_SYSTEM_PROCESSOR MATCHES "^(x86_64|AMD64|amd64)$"
        AND NOT APPLE AND NOT MSVC AND NOT BUILDING_WITH_PYODIDE
        AND NOT CMAKE_CXX_FLAGS MATCHES "-march=")
    include(CheckCXXCompilerFlag)
    check_cxx_compiler_flag(-march=x86-64-v2 PYLIMER_SUPPORTS_X86_64_V2)
    if (PYLIMER_SUPPORTS_X86_64_V2)
        target_compile_options(pylimer_compiler_flags INTERFACE -march=x86-64-v2)
    endif ()
endif ()

# ==============================================================================
# High-performance optimizations (optional)
# ==============================================================================

if (NOT DEFINED HIGH_PERFORMANCE)
    option(HIGH_PERFORMANCE "Enable aggressive compiler optimizations for maximum performance" OFF)
endif ()

if (HIGH_PERFORMANCE)
    if (MSVC)
        target_compile_options(pylimer_compiler_flags INTERFACE /O2)
    else ()
        # Enable aggressive optimizations, but be careful with native flags in CI/packaging
        target_compile_options(pylimer_compiler_flags INTERFACE -O3)

        # On ARM, -mcpu sets both the instruction set and the tuning, while Apple
        # Clang tunes for the M1 with -march=native. On x86, -mcpu is deprecated
        # or not supported.
        if (CMAKE_SYSTEM_PROCESSOR MATCHES "^(arm64|aarch64)$")
            set(_pylimer_native_flag -mcpu=native)
        else ()
            set(_pylimer_native_flag -march=native)
        endif ()

        # Only optimize for this CPU if not cross-compiling and not in CI
        if (NOT CMAKE_CROSSCOMPILING AND NOT DEFINED ENV{CI})
            target_compile_options(pylimer_compiler_flags INTERFACE ${_pylimer_native_flag})
            message(STATUS "HIGH_PERFORMANCE: Enabled ${_pylimer_native_flag} (detected native compilation)")
        else ()
            message(STATUS "HIGH_PERFORMANCE: Skipping ${_pylimer_native_flag} (cross-compilation or CI detected)")
        endif ()
    endif ()
    message(STATUS "HIGH_PERFORMANCE: Aggressive optimizations enabled")
endif ()

# ==============================================================================
# Compiler-specific optimizations and warnings
# ==============================================================================

if (CMAKE_SYSTEM_NAME STREQUAL "Emscripten" OR
        CMAKE_C_COMPILER MATCHES "emcc" OR
        CMAKE_CXX_COMPILER MATCHES "em\\+\\+" OR
        DEFINED ENV{PYODIDE} OR
        DEFINED ENV{PYODIDE_BUILD} OR
        DEFINED ENV{PYODIDE_PACKAGE_BUILD} OR
        PYODIDE_BUILD OR
        BUILDING_WITH_PYODIDE)
    # Emscripten/WebAssembly/Pyodide-specific optimizations
    message(STATUS "Configuring Emscripten/WebAssembly optimizations")

    # Core WebAssembly flags, shared with NLopt (see nlopt.CMakeLists.cmake):
    # - Pyodide ABI: WebAssembly exception handling
    # - Hidden visibility in SIDE_MODULE builds so intra-module calls resolve
    #   directly instead of going through GOT.func / JS stubs[prop] trampolines
    #   (the CMAKE_*_VISIBILITY_PRESET variables are set in the top-level
    #   CMakeLists.txt; the explicit flag also covers targets ignoring them)
    # - WebAssembly SIMD instructions for vector operations
    set(PYLIMER_WASM_COMPILE_FLAGS
        -fwasm-exceptions -fvisibility=hidden -msimd128 -mrelaxed-simd)
    set(PYLIMER_WASM_LINK_FLAGS -fwasm-exceptions)
    if (CMAKE_BUILD_TYPE STREQUAL "Release" OR CMAKE_BUILD_TYPE STREQUAL "RelWithDebInfo")
        # Maximum optimization, link-time optimization, and no assertions
        list(APPEND PYLIMER_WASM_COMPILE_FLAGS -O3 -flto -DNDEBUG)
        list(APPEND PYLIMER_WASM_LINK_FLAGS -flto)
    endif ()

    target_compile_options(pylimer_compiler_flags INTERFACE
        ${PYLIMER_WASM_COMPILE_FLAGS}
        $<$<COMPILE_LANGUAGE:CXX>:-fvisibility-inlines-hidden>
    )
    target_link_options(pylimer_compiler_flags INTERFACE ${PYLIMER_WASM_LINK_FLAGS})

    # Conditionally disable RTTI to reduce binary size, but only if Cereal is disabled
    # since Cereal's polymorphic serialization requires RTTI (uses typeid())
    if (NOT DEFINED CEREALIZABLE)
        # Default: check if CEREALIZABLE option will be enabled (it defaults to ON)
        option(CEREALIZABLE "Enable serialisation of various classes" ON)
    endif ()

    if (NOT CEREALIZABLE)
        target_compile_options(pylimer_compiler_flags INTERFACE -fno-rtti)
        message(STATUS "Emscripten: Disabled RTTI for smaller binary size (Cereal serialization disabled)")
    else ()
        message(STATUS "Emscripten: Keeping RTTI enabled for Cereal serialization")
    endif ()

    if (CMAKE_BUILD_TYPE STREQUAL "Release" OR CMAKE_BUILD_TYPE STREQUAL "RelWithDebInfo")
        # -O3 -flto -DNDEBUG are part of PYLIMER_WASM_COMPILE_FLAGS above;
        # additionally disable Emscripten runtime assertions
        target_link_options(pylimer_compiler_flags INTERFACE "SHELL:-s ASSERTIONS=0")

        message(STATUS "Emscripten Release: Enabled maximum optimizations with SIMD")
    else ()
        # Debug builds: moderate optimization with debug info
        target_compile_options(pylimer_compiler_flags INTERFACE -O1 -g)
        target_link_options(pylimer_compiler_flags INTERFACE
            "SHELL:-s ASSERTIONS=1"
            "SHELL:-s SAFE_HEAP=1"
        )

        message(STATUS "Emscripten Debug: Enabled debug optimizations")
    endif ()

    # Essential Emscripten link options for pybind11 modules
#         "SHELL:-s DISABLE_EXCEPTION_CATCHING=0"
    target_link_options(pylimer_compiler_flags INTERFACE
        "SHELL:-s ALLOW_MEMORY_GROWTH=1"
        "SHELL:-s MAXIMUM_MEMORY=8GB"
        "SHELL:-s MODULARIZE=1"
        "SHELL:-s EXPORT_ES6=1"
    )
elseif (CMAKE_CXX_COMPILER_ID MATCHES "GNU")
    # GCC-specific optimizations and warnings
    if (DEFINED ENV{CI})
        # Reduced warning set for CI to avoid hiding actual errors
        target_compile_options(pylimer_compiler_flags INTERFACE
                -Wall -Wextra
                -Wformat=2 -Winit-self
                -Wmissing-declarations -Woverloaded-virtual
                -Wshadow -Wswitch-default -Wundef
                -Wno-unused-parameter  # Common in template-heavy code
        )
        message(STATUS "CI environment detected: Using reduced warning set for GCC")
    else ()
        # Full warning set for development
        target_compile_options(pylimer_compiler_flags INTERFACE
                -Wall -Wextra -Wpedantic
                -Wcast-align -Wcast-qual -Wctor-dtor-privacy
                -Wdisabled-optimization -Wformat=2 -Winit-self
                -Wmissing-declarations -Wmissing-include-dirs
                -Wold-style-cast -Woverloaded-virtual -Wredundant-decls
                -Wshadow -Wsign-conversion -Wsign-promo
                -Wstrict-overflow=5 -Wswitch-default -Wundef
                -Wno-unused-parameter  # Common in template-heavy code
        )
    endif ()


    # Enable more aggressive optimization for Release builds
    if (CMAKE_BUILD_TYPE STREQUAL "Release" OR CMAKE_BUILD_TYPE STREQUAL "RelWithDebInfo")
        target_compile_options(pylimer_compiler_flags INTERFACE -flto=auto)  # Link-time optimization, run in parallel
        target_link_options(pylimer_compiler_flags INTERFACE -flto=auto)
    endif ()

elseif (CMAKE_CXX_COMPILER_ID MATCHES "Clang")
    # Clang-specific optimizations and warnings
    if (DEFINED ENV{CI})
        # Reduced warning set for CI to avoid hiding actual errors
        target_compile_options(pylimer_compiler_flags INTERFACE
                -Wall -Wextra
                -Wformat=2 -Winit-self
                -Wmissing-declarations -Woverloaded-virtual
                -Wshadow -Wswitch-default -Wundef
                -Wno-unused-parameter
        )
        message(STATUS "CI environment detected: Using reduced warning set for Clang")
    else ()
        # Full warning set for development
        target_compile_options(pylimer_compiler_flags INTERFACE
                -Wall -Wextra -Wpedantic
                -Wcast-align -Wcast-qual -Wctor-dtor-privacy
                -Wdisabled-optimization -Wformat=2 -Winit-self
                -Wmissing-declarations -Wold-style-cast -Woverloaded-virtual
                -Wredundant-decls -Wshadow -Wsign-conversion -Wsign-promo
                -Wstrict-overflow=5 -Wswitch-default -Wundef
                -Wno-unused-parameter
        )
    endif ()


    # Enable LTO for Release builds: ThinLTO for fast (incremental) links,
    # full LTO if runtime performance matters more than build time
    if (CMAKE_BUILD_TYPE STREQUAL "Release" OR CMAKE_BUILD_TYPE STREQUAL "RelWithDebInfo")
        if (HIGH_PERFORMANCE)
            target_compile_options(pylimer_compiler_flags INTERFACE -flto)
            target_link_options(pylimer_compiler_flags INTERFACE -flto)
        else ()
            target_compile_options(pylimer_compiler_flags INTERFACE -flto=thin)
            target_link_options(pylimer_compiler_flags INTERFACE -flto=thin)
            if (APPLE)
                # Lets a relink redo code generation only for what has changed
                target_link_options(pylimer_compiler_flags INTERFACE "LINKER:-cache_path_lto,${CMAKE_BINARY_DIR}/lto-cache")
            endif ()
        endif ()
    endif ()

elseif (CMAKE_CXX_COMPILER_ID MATCHES "MSVC")
    # MSVC-specific optimizations
    if (DEFINED ENV{CI})
        # Reduced warning set for CI to avoid hiding actual errors
        target_compile_options(pylimer_compiler_flags INTERFACE
                /W3                # Standard warning level instead of W4
                /permissive-       # Strict conformance
                /Zc:__cplusplus   # Correct __cplusplus macro
        )
        message(STATUS "CI environment detected: Using reduced warning set for MSVC")
    else ()
        # Full warning set for development
        target_compile_options(pylimer_compiler_flags INTERFACE
                /W4                # High warning level
                /permissive-       # Strict conformance
                /Zc:__cplusplus   # Correct __cplusplus macro
        )
    endif ()


    # Suppress some noisy MSVC warnings
    target_compile_options(pylimer_compiler_flags INTERFACE
            /wd4251  # 'identifier' : class 'type' needs to have dll-interface
            /wd4275  # non dll-interface class used as base for dll-interface class
    )

    # Enable whole program optimization for Release
    if (CMAKE_BUILD_TYPE STREQUAL "Release" OR CMAKE_BUILD_TYPE STREQUAL "RelWithDebInfo")
        target_compile_options(pylimer_compiler_flags INTERFACE /GL)  # Whole program optimization
        set(CMAKE_EXE_LINKER_FLAGS_RELEASE "${CMAKE_EXE_LINKER_FLAGS_RELEASE} /LTCG")
        set(CMAKE_SHARED_LINKER_FLAGS_RELEASE "${CMAKE_SHARED_LINKER_FLAGS_RELEASE} /LTCG")
    endif ()

endif ()

# Enable position-independent code for shared libraries
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

# ==============================================================================
# Utility function to print compilation flags for debugging
# ==============================================================================

function(OUTPUT_FLAGS target_name)
    if (NOT TARGET ${target_name})
        message(WARNING "OUTPUT_FLAGS called with non-existent target: ${target_name}")
        return()
    endif ()

    get_target_property(COMPILE_OPTIONS ${target_name} COMPILE_OPTIONS)
    get_target_property(COMPILE_DEFS ${target_name} COMPILE_DEFINITIONS)
    get_target_property(INCLUDE_DIRS ${target_name} INCLUDE_DIRECTORIES)

    message(STATUS "=== ${target_name} Configuration ===")
    message(STATUS "Build type: ${CMAKE_BUILD_TYPE}")
    message(STATUS "Compiler: ${CMAKE_CXX_COMPILER_ID} ${CMAKE_CXX_COMPILER_VERSION}")

    if (COMPILE_OPTIONS)
        message(STATUS "Compile options: ${COMPILE_OPTIONS}")
    endif ()

    if (COMPILE_DEFS)
        message(STATUS "Compile definitions: ${COMPILE_DEFS}")
    endif ()

    if (CMAKE_BUILD_TYPE STREQUAL "Debug")
        message(STATUS "Debug flags: ${CMAKE_CXX_FLAGS_DEBUG}")
    elseif (CMAKE_BUILD_TYPE STREQUAL "Release")
        message(STATUS "Release flags: ${CMAKE_CXX_FLAGS_RELEASE}")
    elseif (CMAKE_BUILD_TYPE STREQUAL "RelWithDebInfo")
        message(STATUS "RelWithDebInfo flags: ${CMAKE_CXX_FLAGS_RELWITHDEBINFO}")
    endif ()

    message(STATUS "==================================")
endfunction()

message(STATUS "Compiler configuration completed for ${CMAKE_BUILD_TYPE} build")
