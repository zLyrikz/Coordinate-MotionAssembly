cmake_minimum_required(VERSION 3.19)
project(CoordinateMotionAssemblies VERSION 1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

option(COORDMOTION_USE_LOCAL_DEPS "Search dependencies from SourceCode/OpenSource/local first" ON)
option(COORDMOTION_BUILD_GUI "Build the Windows GUI application" ON)
option(COORDMOTION_BUILD_CLI "Build command line tools" OFF)
option(COORDMOTION_BUILD_EXPERIMENTS "Build legacy/internal experiments" OFF)
option(COORDMOTION_BUILD_TESTS "Build tests" OFF)

set(COORDMOTION_LOCAL_DIR "${CMAKE_CURRENT_SOURCE_DIR}/local" CACHE PATH
    "Local dependency directory. The release dependency zip should be extracted here.")
set(COORDMOTION_ALGLIB_ROOT "" CACHE PATH
    "Optional ALGLIB package root override. The default dependency package provides local/src/alglib.")

set(CMAKE_MODULE_PATH
    ${CMAKE_MODULE_PATH}
    "${CMAKE_CURRENT_SOURCE_DIR}/cmake")

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

if(MSVC)
    add_compile_definitions(_USE_MATH_DEFINES NOMINMAX)
endif()

add_compile_definitions(UNITTEST_DATAPATH="${CMAKE_CURRENT_SOURCE_DIR}/data")

set(CMAKE_LIBRARY_OUTPUT_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/bin")
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/bin")

if(COORDMOTION_USE_LOCAL_DEPS)
    list(PREPEND CMAKE_PREFIX_PATH
        "${COORDMOTION_LOCAL_DIR}/vcpkg_installed/x64-windows"
        "${COORDMOTION_LOCAL_DIR}/packages/vcpkg_installed/x64-windows"
        "${COORDMOTION_LOCAL_DIR}/packages/embree3/install"
        "${COORDMOTION_LOCAL_DIR}/packages/cgal"
        "${COORDMOTION_LOCAL_DIR}/packages/tbb"
        "${COORDMOTION_LOCAL_DIR}/packages/gmp"
        "${COORDMOTION_LOCAL_DIR}/packages/mpfr"
        "${COORDMOTION_LOCAL_DIR}/packages/clp"
        "${COORDMOTION_LOCAL_DIR}/packages/nlohmann_json")
endif()

function(coordmotion_select_alglib_root out_var)
    if(COORDMOTION_ALGLIB_ROOT AND EXISTS "${COORDMOTION_ALGLIB_ROOT}/src/ap.h")
        set(${out_var} "${COORDMOTION_ALGLIB_ROOT}" PARENT_SCOPE)
        return()
    endif()

    set(_candidates
        "${COORDMOTION_LOCAL_DIR}/src/alglib"
        "${COORDMOTION_LOCAL_DIR}/packages/alglib"
        "$ENV{ALGLIB_ROOT}")

    foreach(_candidate IN LISTS _candidates)
        if(_candidate AND EXISTS "${_candidate}/src/ap.h")
            set(${out_var} "${_candidate}" PARENT_SCOPE)
            return()
        endif()
    endforeach()

    message(FATAL_ERROR
        "ALGLIB was not found. The Windows dependency package should provide ALGLIB at "
        "${COORDMOTION_LOCAL_DIR}/src/alglib. "
        "Alternatively, set -DCOORDMOTION_ALGLIB_ROOT=<path-to-alglib>. "
        "The directory must contain src/ap.h.")
endfunction()

coordmotion_select_alglib_root(COORDMOTION_SELECTED_ALGLIB_ROOT)
message(STATUS "Using ALGLIB from: ${COORDMOTION_SELECTED_ALGLIB_ROOT}")
file(GLOB COORDMOTION_ALGLIB_SOURCES CONFIGURE_DEPENDS
    "${COORDMOTION_SELECTED_ALGLIB_ROOT}/src/*.cpp"
    "${COORDMOTION_SELECTED_ALGLIB_ROOT}/src/*.h")
get_filename_component(COORDMOTION_ALGLIB_INCLUDE_PARENT
    "${COORDMOTION_SELECTED_ALGLIB_ROOT}" DIRECTORY)

find_package(nlohmann_json CONFIG REQUIRED)
find_package(Eigen3 CONFIG REQUIRED)

add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/ext")

file(GLOB COORDMOTION_DISASSEMBLY_SOURCES CONFIGURE_DEPENDS
    "${CMAKE_CURRENT_SOURCE_DIR}/src/Disassembly/*.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/src/Disassembly/*.h")

file(GLOB COORDMOTION_MODELING_SOURCES CONFIGURE_DEPENDS
    "${CMAKE_CURRENT_SOURCE_DIR}/src/Modeling/*.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/src/Modeling/*.h")

file(GLOB COORDMOTION_DESIGN_SOURCES CONFIGURE_DEPENDS
    "${CMAKE_CURRENT_SOURCE_DIR}/src/Design/*.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/src/Design/*.h")

file(GLOB COORDMOTION_MESH_SOURCES CONFIGURE_DEPENDS
    "${CMAKE_CURRENT_SOURCE_DIR}/src/Mesh/*.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/src/Mesh/*.h")

file(GLOB COORDMOTION_UTILITY_SOURCES CONFIGURE_DEPENDS
    "${CMAKE_CURRENT_SOURCE_DIR}/src/Utility/*.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/src/Utility/*.h")

add_library(coordmotion_core STATIC
    ${COORDMOTION_ALGLIB_SOURCES}
    ${COORDMOTION_DISASSEMBLY_SOURCES}
    ${COORDMOTION_MODELING_SOURCES}
    ${COORDMOTION_DESIGN_SOURCES}
    ${COORDMOTION_MESH_SOURCES}
    ${COORDMOTION_UTILITY_SOURCES})

add_library(CoordinateMotionAssemblies::core ALIAS coordmotion_core)

get_property(ext_include GLOBAL PROPERTY ext_include_property)
get_property(ext_defs GLOBAL PROPERTY ext_defs_property)
get_property(ext_lib GLOBAL PROPERTY ext_lib_property)

target_include_directories(coordmotion_core PUBLIC
    "${CMAKE_CURRENT_SOURCE_DIR}/src"
    "${COORDMOTION_ALGLIB_INCLUDE_PARENT}")

target_include_directories(coordmotion_core SYSTEM PUBLIC
    ${ext_include})

target_compile_definitions(coordmotion_core PUBLIC ${ext_defs})

if(MSVC)
    target_compile_options(coordmotion_core PRIVATE /bigobj)
endif()

find_package(TBB CONFIG REQUIRED)
find_package(embree 3 CONFIG REQUIRED)

target_link_libraries(coordmotion_core PUBLIC
    CGAL::CGAL
    TBB::tbb
    embree
    ${ext_lib})

target_include_directories(coordmotion_core BEFORE PRIVATE ${CGAL_INCLUDE_DIRS})

if(COORDMOTION_BUILD_GUI)
    file(GLOB COORDMOTION_RENDER_SOURCES CONFIGURE_DEPENDS
        "${CMAKE_CURRENT_SOURCE_DIR}/src/Render/*.cpp"
        "${CMAKE_CURRENT_SOURCE_DIR}/src/Render/*.h")

    add_library(coordmotion_render STATIC
        ${COORDMOTION_RENDER_SOURCES})

    target_include_directories(coordmotion_render PUBLIC
        "${CMAKE_CURRENT_SOURCE_DIR}/src"
        "${COORDMOTION_ALGLIB_INCLUDE_PARENT}")

    target_include_directories(coordmotion_render SYSTEM PUBLIC
        ${ext_include})

    if(MSVC)
        target_compile_options(coordmotion_render PRIVATE /bigobj)
    endif()

    target_link_libraries(coordmotion_render PUBLIC
        coordmotion_core
        TBB::tbb
        ${ext_lib})

    add_executable(coordmotion_gui "${CMAKE_CURRENT_SOURCE_DIR}/src/main.cpp")
    target_link_libraries(coordmotion_gui PUBLIC
        coordmotion_core
        coordmotion_render)

    set(COORDMOTION_RUNTIME_DLLS
        "${COORDMOTION_LOCAL_DIR}/packages/embree3/install/bin/embree3.dll"
        "${COORDMOTION_LOCAL_DIR}/packages/embree3/install/bin/msvcp140.dll"
        "${COORDMOTION_LOCAL_DIR}/packages/embree3/install/bin/vcruntime140.dll"
        "${COORDMOTION_LOCAL_DIR}/packages/embree3/install/bin/vcruntime140_1.dll"
        "${COORDMOTION_LOCAL_DIR}/vcpkg_installed/x64-windows/bin/gmp-10.dll"
        "${COORDMOTION_LOCAL_DIR}/vcpkg_installed/x64-windows/bin/mpfr-6.dll"
        "${COORDMOTION_LOCAL_DIR}/vcpkg_installed/x64-windows/bin/tbb12.dll"
        "${COORDMOTION_LOCAL_DIR}/vcpkg_installed/x64-windows/bin/tbbmalloc.dll"
        "${COORDMOTION_LOCAL_DIR}/vcpkg_installed/x64-windows/bin/tbbmalloc_proxy.dll")

    foreach(_runtime_dll IN LISTS COORDMOTION_RUNTIME_DLLS)
        if(EXISTS "${_runtime_dll}")
            add_custom_command(TARGET coordmotion_gui POST_BUILD
                COMMAND "${CMAKE_COMMAND}" -E copy_if_different
                    "${_runtime_dll}"
                    "$<TARGET_FILE_DIR:coordmotion_gui>"
                VERBATIM)
        endif()
    endforeach()
endif()

if(COORDMOTION_BUILD_CLI)
    message(STATUS "COORDMOTION_BUILD_CLI is reserved for the cleaned command-line pipeline.")
endif()

if(COORDMOTION_BUILD_TESTS)
    enable_testing()
endif()
