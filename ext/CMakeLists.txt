cmake_minimum_required(VERSION 3.1)
set(CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} ${CMAKE_CURRENT_SOURCE_DIR}/cmake)

# eigen
set(EIGEN3_INCLUDE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/eigen)

# filesystem
set(FILESYSTEM_INCLUDE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/filesystem)

#ShapeOp
find_package(ShapeOp)

#OpenMesh
find_package(OpenMesh)

# pugixml
find_package(PUGIXML REQUIRED)

# quickhull
find_package(QuickHull REQUIRED)

# clipper
find_package(Clipper REQUIRED)

find_package(CGAL REQUIRED)

#LIBIGL
set(LIBIGL_WITH_OPENGL ON CACHE BOOL "Use OpenGL" FORCE)
set(LIBIGL_WITH_OPENGL_GLFW ON CACHE BOOL "Use GLFW" FORCE)
set(LIBIGL_WITH_OPENGL_GLFW_IMGUI ON CACHE BOOL "Use ImGui"  FORCE)
#set(LIBIGL_WITH_CGAL ON CACHE BOOL "Use CGAL" FORCE)
set(LIBIGL_WITH_CGAL OFF CACHE BOOL "Disable embedded CGAL" FORCE)
set(LIBIGL_WITH_PNG ON CACHE BOOL "Use Png"  FORCE)
# option(LIBIGL_WITH_TRIANGLE          "Use Triangle"       ON)

set(LIBIGL_WITH_TRIANGLE ON CACHE BOOL "Use Triangle" FORCE)
set(LIBIGL_INCLUDE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/libigl/include)
set(LIBIGL_LOCAL_EXTERNAL_DIR "${CMAKE_CURRENT_SOURCE_DIR}/libigl/external")
set(LIBIGL_SKIP_DOWNLOAD ON CACHE BOOL "Use vendored libigl external dependencies" FORCE)

foreach(_libigl_dependency IN ITEMS glad glfw imgui imguizmo libigl-imgui stb triangle)
    if(NOT EXISTS "${LIBIGL_LOCAL_EXTERNAL_DIR}/${_libigl_dependency}")
        message(FATAL_ERROR
            "Missing local libigl dependency: ${LIBIGL_LOCAL_EXTERNAL_DIR}/${_libigl_dependency}. "
            "The open-source build is offline and expects libigl external dependencies to be vendored.")
    endif()
endforeach()
message(STATUS "Using libigl external dependencies from: ${LIBIGL_LOCAL_EXTERNAL_DIR}")

list(APPEND CMAKE_MODULE_PATH "${LIBIGL_INCLUDE_DIR}/../cmake")
include(libigl)
# add_subdirectory(${TOPOLITE_EXTERNAL}/libigl)

#NANOGUI
if(BUILD_TOPOGUI)
    set(NANOGUI_BACKEND "OpenGL" CACHE STRING "Choose the backend used for rendering" FORCE)
    find_package(NanoGUI)
    set(NANOGUI_INCLUDE_DIRS ${NANOGUI_INCLUDE_DIRS} ${NANOGUI_EXTRA_INCS} PARENT_SCOPE)
    set(NANOGUI_EXTRA_DEFS ${NANOGUI_EXTRA_DEFS} PARENT_SCOPE)
    set(NANOGUI_DIR ${NANOGUI_DIR} PARENT_SCOPE)
endif()

# TBB
# Now integrate via vcpkg
# Handled in cmake/TopoliteDependencies.cmake
# if(WIN32)
#     set(TBB_BUILD_STATIC            ON CACHE BOOL " " FORCE)
#     set(TBB_BUILD_SHARED            OFF CACHE BOOL " " FORCE)
#     set(TBB_BUILD_TBBMALLOC         ON  CACHE BOOL " " FORCE) # needed for CGAL's parallel mesher
#     set(TBB_BUILD_TBBMALLOC_PROXY   OFF CACHE BOOL " " FORCE)
#     set(TBB_BUILD_TESTS             OFF CACHE BOOL " " FORCE)
#     # add_subdirectory(${TOPOLITE_EXTERNAL}/tbb)
#     # set(TBB_INCLUDE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/tbb/include)
#     # set(TBB_IMPORTED_TARGETS tbb_static tbbmalloc_static)
#     # list(APPEND CMAKE_PREFIX_PATH ${CMAKE_CURRENT_SOURCE_DIR}/tbb/cmake)
#     find_package(TBB REQUIRED tbb_preview)
# else()
#     set(TBB_BUILD_STATIC            ON CACHE BOOL " " FORCE)
#     set(TBB_BUILD_SHARED            OFF CACHE BOOL " " FORCE)
#     set(TBB_BUILD_TBBMALLOC         ON  CACHE BOOL " " FORCE) # needed for CGAL's parallel mesher
#     set(TBB_BUILD_TBBMALLOC_PROXY   OFF CACHE BOOL " " FORCE)
#     set(TBB_BUILD_TESTS             OFF CACHE BOOL " " FORCE)
#     add_subdirectory(${TOPOLITE_EXTERNAL}/tbb)
#     set(TBB_INCLUDE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/tbb/include)
#     set(TBB_IMPORTED_TARGETS tbb_static tbbmalloc_static)
# endif()


# CLP
set(BUILD_SHARED_LIBS OFF CACHE STRING "Build clp using static library" FORCE)
add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/clp)
set(CLP_INCLUDE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/clp/Clp/src
        ${CMAKE_CURRENT_SOURCE_DIR}/clp/Clp/src/OsiClp
        ${CMAKE_CURRENT_SOURCE_DIR}/clp/ext/CoinUtils/src
        ${CMAKE_CURRENT_SOURCE_DIR}/clp/ext/Osi/src/Osi)
set(CLP_LIBRARIES CoinUtils Osi Clp OsiClpSolver)

## IPOPT
find_package(IPOPT)

## Pybind11
if(BUILD_TOPOPYBIND)
    #Pybind11
    if(WIN32)
        set(PYTHON_EXECUTABLE $ENV{USERPROFILE}/anaconda3/python.exe)
    endif()
    set(PYBIND11_CPP_STANDARD -std=c++11)
    set(PYBIND11_PYTHON_VERSION 3.7)
    add_subdirectory(pybind11)
endif()

if(BUILD_TOPOTEST)
    message(STATUS "\n HEYHEYHEYHEYHEYHEYHEYHEYHEYHEYHEYHEYHEY")
    message(STATUS ${CMAKE_CURRENT_SOURCE_DIR}/catch2)
    message(STATUS "\n HEYHEYHEYHEYHEYHEYHEYHEYHEYHEYHEYHEYHEYHEY")
    add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/catch2)
    list(APPEND CMAKE_MODULE_PATH ${CMAKE_CURRENT_SOURCE_DIR}/catch2/contrib)
endif()


#JSON
if(EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/json/CMakeLists.txt)
    set(JSON_BuildTests OFF CACHE INTERNAL "")
    add_subdirectory(json)
    set(JSON_INCLUDE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/json/include)
else()
    find_package(nlohmann_json CONFIG REQUIRED)
    set(JSON_INCLUDE_DIR "")
endif()
#Set external inlude path/library/definitions


# autodiff is header-only. Define the target locally so configure does not
# depend on autodiff's optional Conda/CUDA probing.
set(autodiff_ROOT "${CMAKE_CURRENT_SOURCE_DIR}/autodiff-1.1.2")
if(NOT EXISTS "${autodiff_ROOT}/autodiff/common/meta.hpp")
    message(FATAL_ERROR
        "autodiff not found at the expected local path: ${autodiff_ROOT}. "
        "Extract or vendor autodiff under SourceCode/OpenSource/ext/autodiff-1.1.2.")
endif()
if(NOT TARGET autodiff::autodiff)
    add_library(autodiff INTERFACE)
    add_library(autodiff::autodiff ALIAS autodiff)
    target_compile_features(autodiff INTERFACE cxx_std_17)
    target_compile_definitions(autodiff INTERFACE AUTODIFF_EIGEN_FOUND)
    target_include_directories(autodiff INTERFACE "${autodiff_ROOT}")
    target_link_libraries(autodiff INTERFACE Eigen3::Eigen)
endif()
set(autodiff_INCLUDE_DIR ${autodiff_ROOT})
set(autodiff_LIBRARIES autodiff::autodiff)

# discregrid library
#include_directories(${PROJECT_SOURCE_DIR}/discregrid/include)
#link_directories(${PROJECT_SOURCE_DIR}/lib)
add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/discregrid)
set(discregrid_INCLUDE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/discregrid/include)
#set(discregrid_LIBRARIES optimized Discregrid debug Discregrid_d)

# finite-diff only uses spdlog for debug messages. Provide a local compatibility
# target so finite-diff does not FetchContent spdlog during configure.
if(NOT TARGET spdlog::spdlog)
    add_library(coordmotion_spdlog_stub INTERFACE)
    target_include_directories(coordmotion_spdlog_stub INTERFACE
        "${CMAKE_CURRENT_SOURCE_DIR}/spdlog_stub")
    add_library(spdlog::spdlog ALIAS coordmotion_spdlog_stub)
    message(STATUS "Using local spdlog compatibility stub from: ${CMAKE_CURRENT_SOURCE_DIR}/spdlog_stub")
endif()

# numerical differentiation
include(finite-diff)
#add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/finite-diff-1.0.2)
set(finitediff_INCLUDE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/finite-diff-1.0.2)
set(finitediff_LIBRARIES finitediff::finitediff)

# # qhull integrated with vcpkg
# set(Qhull_DIR ${CMAKE_CURRENT_SOURCE_DIR}/qhull-2020.2/install/lib/cmake/Qhull)
# find_package(Qhull REQUIRED)
# #add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/qhull-2020.2)
# set(QHULL_INCLUDE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/qhull-2020.2/install/include)
# # set(QHULL_LIBRARIES Qhull::qhull_r Qhull::qhullcpp Qhull::qhullstatic Qhull::qhullstatic_r)
# set(QHULL_LIBRARIES Qhull::qhull)


set(ext_include ${CPPSUBPROCESS_INCLUDE_DIR}
                ${PUGIXML_INCLUDE_DIR}
                ${QUICKHULL_INCLUDE_DIR}
                ${CLIPPER_INCLUDE_DIR}
                ${LIBIGL_INCLUDE_DIR}
                ${OPENMESH_INCLUDE_DIR}
                ${ShapeOp_INCLUDE_DIR}
                # ${TBB_INCLUDE_DIR}
                ${EIGEN3_INCLUDE_DIR}
                ${CLP_INCLUDE_DIR}
                ${JSON_INCLUDE_DIR}
                ${autodiff_INCLUDE_DIR}
		        ${discregrid_INCLUDE_DIR}
                ${finitediff_INCLUDE_DIR}
                ${QHULL_INCLUDE_DIR}
                )

set(ext_lib ${PUGIXML_LIBRARIES}
            ${QUICKHULL_LIBRARIES}
            ${CLIPPER_LIBRARIES}
            # ${TBB_IMPORTED_TARGETS}    
            # TBB::tbb       
            igl::core
            #igl::cgal
            igl::opengl_glfw
            igl::opengl_glfw_imgui
            igl::png
            igl::triangle
            OpenMeshCore
            OpenMeshTools
            ShapeOp
            ${CLP_LIBRARIES}
            nlohmann_json::nlohmann_json
            ${autodiff_LIBRARIES}
            Discregrid
            # optimized Discregrid
            # debug Discregrid_d
            ${finitediff_LIBRARIES}
            ${QHULL_LIBRARIES}
            )

set(ext_defs ${NANOGUI_EXTRA_DEFS})

if(IPOPT_FOUND)
    set(ext_include ${ext_include} ${IPOPT_INCLUDE_DIRS})
    set(ext_lib ${ext_lib} ${IPOPT_LIBRARIES})
endif()

set_property(GLOBAL PROPERTY ext_include_property "${ext_include}")
set_property(GLOBAL PROPERTY ext_lib_property "${ext_lib}")
set_property(GLOBAL PROPERTY ext_defs_property "${ext_defs}")
set_property(GLOBAL PROPERTY IPOPT_FOUND ${IPOPT_FOUND})
