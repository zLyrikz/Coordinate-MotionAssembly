if(CLIPPER_FOUND)
    return()
endif()

get_filename_component(_CLIPPER_ROOT "${CMAKE_CURRENT_LIST_DIR}/../clipper" ABSOLUTE)

if(NOT EXISTS "${_CLIPPER_ROOT}/clipper.hpp")
    message(FATAL_ERROR
        "Clipper not found at the expected local path: ${_CLIPPER_ROOT}. "
        "Extract or vendor Clipper under SourceCode/OpenSource/ext/clipper.")
endif()

set(CLIPPER_INCLUDE_DIR "${_CLIPPER_ROOT}" CACHE PATH "Local Clipper include directory" FORCE)

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(Clipper
        "\nClipper not found"
        CLIPPER_INCLUDE_DIR)
mark_as_advanced(CLIPPER_INCLUDE_DIR)

message(STATUS "Using local Clipper from: ${_CLIPPER_ROOT}")

if(NOT TARGET Clipper)
    add_subdirectory("${_CLIPPER_ROOT}" "${CMAKE_CURRENT_BINARY_DIR}/clipper")
endif()
set(CLIPPER_LIBRARIES Clipper)
