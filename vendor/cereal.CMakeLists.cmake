# load the cereal library (header-only serialization)
include(FetchContent)

if (NOT DEFINED cereal_LOADED)
    message(STATUS "Using FetchContent to load cereal")
    FetchContent_Declare(
        cereal
        GIT_REPOSITORY https://github.com/USCiLab/cereal.git
        GIT_TAG v1.3.2
        GIT_SHALLOW TRUE
        # Only the headers are needed: a directory without a CMakeLists.txt
        # makes FetchContent skip cereal's own build configuration
        SOURCE_SUBDIR headers-only
    )
    FetchContent_MakeAvailable(cereal)

    set(cereal_INCLUDE_DIRS "${cereal_SOURCE_DIR}/include")

    if (NOT TARGET cereal)
        add_library(cereal INTERFACE)
        target_include_directories(cereal SYSTEM INTERFACE "${cereal_INCLUDE_DIRS}")
    endif ()

    set(cereal_LOADED ON)
endif ()

if (NOT DEFINED CEREALIZABLE)
    option(CEREALIZABLE "Enable serialisation of various classes" ON)
endif ()
if (CEREALIZABLE)
    add_compile_definitions(CEREALIZABLE)
    message(STATUS "Enabling serialization for classes in the project. Use the CEREALIZABLE CMake option to enable/disable this feature.")
else ()
    message(STATUS "Disabling serialization for classes in the project. Use the CEREALIZABLE CMake option to enable/disable this feature.")
endif ()
