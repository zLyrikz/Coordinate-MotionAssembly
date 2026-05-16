# Find the QUICKHULL XML parsing library.
#
# Sets the usual variables expected for find_package scripts:
#
# QUICKHULL_INCLUDE_DIR - header location
# QUICKHULL_LIBRARIES - library to link against
# QUICKHULL_FOUND - true if QUICKHULL was found.

if(QUICKHULL_FOUND)
    return()
endif()

get_filename_component(_QUICKHULL_ROOT "${CMAKE_CURRENT_LIST_DIR}/../quickhull" ABSOLUTE)

if(NOT EXISTS "${_QUICKHULL_ROOT}/QuickHull.hpp")
    message(FATAL_ERROR
        "QuickHull not found at the expected local path: ${_QUICKHULL_ROOT}. "
        "Extract or vendor QuickHull under SourceCode/OpenSource/ext/quickhull.")
endif()

set(QUICKHULL_INCLUDE_DIR "${_QUICKHULL_ROOT}" CACHE PATH "Local QuickHull include directory" FORCE)

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(QuickHull
        "\nQuickhull not found"
        QUICKHULL_INCLUDE_DIR)
mark_as_advanced(QUICKHULL_INCLUDE_DIR)

message(STATUS "Using local QuickHull from: ${_QUICKHULL_ROOT}")

if(NOT TARGET quickhull)
    add_subdirectory("${_QUICKHULL_ROOT}" "${CMAKE_CURRENT_BINARY_DIR}/quickhull")
endif()
set(QUICKHULL_LIBRARIES quickhull)
