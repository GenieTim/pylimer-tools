# load the Spectra library (header-only)
include(FetchContent)
message(STATUS "Using FetchContent to load Spectra")

FetchContent_Declare(
        Spectra
        GIT_REPOSITORY https://github.com/yixuan/spectra.git
        GIT_TAG v1.2.0
        GIT_SHALLOW TRUE
        # Only the headers are needed: a directory without a CMakeLists.txt
        # makes FetchContent skip Spectra's own build configuration, whose
        # install rules cannot export the Eigen target of FetchContent
        SOURCE_SUBDIR headers-only
)
FetchContent_MakeAvailable(Spectra)

set(Spectra_INCLUDE_DIRS "${spectra_SOURCE_DIR}/include")

if (NOT TARGET Spectra)
    add_library(Spectra INTERFACE)
    target_include_directories(Spectra SYSTEM INTERFACE "${Spectra_INCLUDE_DIRS}")
    target_link_libraries(Spectra INTERFACE Eigen3::Eigen)
endif ()
