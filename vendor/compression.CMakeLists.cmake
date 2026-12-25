# ==============================================================================
# Optional Compression Libraries (zlib for .gz, libzstd for .zst)
# ==============================================================================

if (NOT DEFINED compression_LOADED)
    if (BUILDING_WITH_PYODIDE)
        set(_pylimer_compression_default OFF)
    else ()
        set(_pylimer_compression_default ON)
    endif ()

    option(PYLIMER_WITH_ZLIB "Enable gzip (.gz) file compression support via zlib" ${_pylimer_compression_default})
    option(PYLIMER_WITH_ZSTD "Enable zstd (.zst) file compression support via libzstd" ${_pylimer_compression_default})

    if (PYLIMER_WITH_ZLIB)
        find_package(ZLIB QUIET)
        if (ZLIB_FOUND AND TARGET ZLIB::ZLIB)
            set(PYLIMER_HAS_ZLIB ON CACHE INTERNAL "Whether zlib gzip support is available")
            message(STATUS "Compression: zlib found (${ZLIB_VERSION_STRING}) - gzip (.gz) support enabled")
        else ()
            set(PYLIMER_HAS_ZLIB OFF CACHE INTERNAL "Whether zlib gzip support is available")
            message(STATUS "Compression: zlib not found - gzip (.gz) support disabled")
        endif ()
    else ()
        set(PYLIMER_HAS_ZLIB OFF CACHE INTERNAL "Whether zlib gzip support is available")
        message(STATUS "Compression: gzip (.gz) support disabled via PYLIMER_WITH_ZLIB=OFF")
    endif ()

    if (PYLIMER_WITH_ZSTD)
        set(_pylimer_zstd_found OFF)
        set(_pylimer_zstd_target "")
        set(_pylimer_zstd_include "")
        set(_pylimer_zstd_library "")

        # Hint common Homebrew prefixes on macOS when searching for zstd
        set(_pylimer_zstd_hints "")
        if (APPLE)
            foreach (_prefix IN ITEMS "/opt/homebrew" "/usr/local")
                if (EXISTS "${_prefix}/opt/zstd")
                    list(APPEND _pylimer_zstd_hints "${_prefix}/opt/zstd")
                endif ()
                if (EXISTS "${_prefix}/include/zstd.h")
                    list(APPEND _pylimer_zstd_hints "${_prefix}")
                endif ()
            endforeach ()
        endif ()

        # 1. Try CMake config package. Prefers shared, except on macOS: wheels do
        #    not bundle dylibs, so they must not depend on Homebrew's libzstd.
        find_package(zstd CONFIG QUIET HINTS ${_pylimer_zstd_hints})
        if (APPLE AND TARGET zstd::libzstd_static)
            set(_pylimer_zstd_found ON)
            set(_pylimer_zstd_target zstd::libzstd_static)
        elseif (TARGET zstd::libzstd_shared)
            set(_pylimer_zstd_found ON)
            set(_pylimer_zstd_target zstd::libzstd_shared)
        elseif (TARGET zstd::libzstd_static)
            set(_pylimer_zstd_found ON)
            set(_pylimer_zstd_target zstd::libzstd_static)
        endif ()

        # 2. Fallback to pkg-config
        if (NOT _pylimer_zstd_found)
            find_package(PkgConfig QUIET)
            if (PkgConfig_FOUND)
                pkg_check_modules(ZSTD QUIET IMPORTED_TARGET libzstd)
                if (TARGET PkgConfig::ZSTD)
                    set(_pylimer_zstd_found ON)
                    set(_pylimer_zstd_target PkgConfig::ZSTD)
                endif ()
            endif ()
        endif ()

        # 3. Fallback to manual header + library search
        if (NOT _pylimer_zstd_found)
            find_path(ZSTD_INCLUDE_DIR zstd.h
                HINTS /opt/homebrew/opt/zstd/include /usr/local/opt/zstd/include
                      /opt/homebrew/include /usr/local/include
            )
            find_library(ZSTD_LIBRARY NAMES zstd libzstd
                HINTS /opt/homebrew/opt/zstd/lib /usr/local/opt/zstd/lib
                      /opt/homebrew/lib /usr/local/lib
            )
            if (ZSTD_INCLUDE_DIR AND ZSTD_LIBRARY)
                set(_pylimer_zstd_found ON)
                set(_pylimer_zstd_include "${ZSTD_INCLUDE_DIR}")
                set(_pylimer_zstd_library "${ZSTD_LIBRARY}")
            endif ()
        endif ()

        if (_pylimer_zstd_found)
            if (NOT TARGET pylimer_zstd)
                add_library(pylimer_zstd INTERFACE)
                if (_pylimer_zstd_target)
                    target_link_libraries(pylimer_zstd INTERFACE ${_pylimer_zstd_target})
                else ()
                    target_include_directories(pylimer_zstd SYSTEM INTERFACE "${_pylimer_zstd_include}")
                    target_link_libraries(pylimer_zstd INTERFACE "${_pylimer_zstd_library}")
                endif ()
            endif ()
            set(PYLIMER_HAS_ZSTD ON CACHE INTERNAL "Whether libzstd zstd support is available")
            if (_pylimer_zstd_target)
                message(STATUS "Compression: libzstd found (${_pylimer_zstd_target}) - zstd (.zst) support enabled")
            else ()
                message(STATUS "Compression: libzstd found (${_pylimer_zstd_library}) - zstd (.zst) support enabled")
            endif ()
        else ()
            set(PYLIMER_HAS_ZSTD OFF CACHE INTERNAL "Whether libzstd zstd support is available")
            message(STATUS "Compression: libzstd not found - zstd (.zst) support disabled")
        endif ()
    else ()
        set(PYLIMER_HAS_ZSTD OFF CACHE INTERNAL "Whether libzstd zstd support is available")
        message(STATUS "Compression: zstd (.zst) support disabled via PYLIMER_WITH_ZSTD=OFF")
    endif ()

    set(compression_LOADED ON)
endif ()
