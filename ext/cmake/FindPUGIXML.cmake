# Find the pugixml XML parsing library.
#
# Sets the usual variables expected for find_package scripts:
#
# PUGIXML_INCLUDE_DIR - header location
# PUGIXML_LIBRARIES - library to link against
# PUGIXML_FOUND - true if pugixml was found.

if(PUGIXML_FOUND)
    return()
endif()

get_filename_component(_PUGIXML_ROOT "${CMAKE_CURRENT_LIST_DIR}/../pugixml" ABSOLUTE)
set(_PUGIXML_INCLUDE_DIR "${_PUGIXML_ROOT}/src")

if(NOT EXISTS "${_PUGIXML_INCLUDE_DIR}/pugixml.hpp")
    message(FATAL_ERROR
        "PUGIXML not found at the expected local path: ${_PUGIXML_INCLUDE_DIR}. "
        "Extract or vendor pugixml under SourceCode/OpenSource/ext/pugixml.")
endif()

set(PUGIXML_INCLUDE_DIR "${_PUGIXML_INCLUDE_DIR}" CACHE PATH "Local pugixml include directory" FORCE)

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(PUGIXML
        "\nPUGIXML not found"
        PUGIXML_INCLUDE_DIR)
mark_as_advanced(PUGIXML_INCLUDE_DIR)

message(STATUS "Using local PUGIXML from: ${_PUGIXML_ROOT}")

if(NOT TARGET pugixml)
    set(BUILD_SHARED_LIBS OFF CACHE BOOL "Build pugixml using static library" FORCE)
    add_subdirectory("${_PUGIXML_ROOT}" "${CMAKE_CURRENT_BINARY_DIR}/pugixml")
endif()
set(PUGIXML_LIBRARIES pugixml)
