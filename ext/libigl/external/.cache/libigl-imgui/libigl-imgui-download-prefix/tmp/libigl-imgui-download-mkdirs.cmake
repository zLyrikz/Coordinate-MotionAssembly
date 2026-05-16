# Distributed under the OSI-approved BSD 3-Clause License.  See accompanying
# file LICENSE.rst or https://cmake.org/licensing for details.

cmake_minimum_required(VERSION ${CMAKE_VERSION}) # this file comes with cmake

# If CMAKE_DISABLE_SOURCE_CHANGES is set to true and the source directory is an
# existing directory in our source tree, calling file(MAKE_DIRECTORY) on it
# would cause a fatal error, even though it would be a no-op.
if(NOT EXISTS "F:/yukun/project/Non-sequentialAssembly/SourceCode/ext/libigl/cmake/../external/libigl-imgui")
  file(MAKE_DIRECTORY "F:/yukun/project/Non-sequentialAssembly/SourceCode/ext/libigl/cmake/../external/libigl-imgui")
endif()
file(MAKE_DIRECTORY
  "E:/dev/build/NonSequentialAssembly/vs2019-x64/libigl-imgui-build"
  "F:/yukun/project/Non-sequentialAssembly/SourceCode/ext/libigl/external/.cache/libigl-imgui/libigl-imgui-download-prefix"
  "F:/yukun/project/Non-sequentialAssembly/SourceCode/ext/libigl/external/.cache/libigl-imgui/libigl-imgui-download-prefix/tmp"
  "F:/yukun/project/Non-sequentialAssembly/SourceCode/ext/libigl/external/.cache/libigl-imgui/libigl-imgui-download-prefix/src/libigl-imgui-download-stamp"
  "F:/yukun/project/Non-sequentialAssembly/SourceCode/ext/libigl/external/.cache/libigl-imgui/libigl-imgui-download-prefix/src"
  "F:/yukun/project/Non-sequentialAssembly/SourceCode/ext/libigl/external/.cache/libigl-imgui/libigl-imgui-download-prefix/src/libigl-imgui-download-stamp"
)

set(configSubDirs Debug;Release;MinSizeRel;RelWithDebInfo)
foreach(subDir IN LISTS configSubDirs)
    file(MAKE_DIRECTORY "F:/yukun/project/Non-sequentialAssembly/SourceCode/ext/libigl/external/.cache/libigl-imgui/libigl-imgui-download-prefix/src/libigl-imgui-download-stamp/${subDir}")
endforeach()
if(cfgdir)
  file(MAKE_DIRECTORY "F:/yukun/project/Non-sequentialAssembly/SourceCode/ext/libigl/external/.cache/libigl-imgui/libigl-imgui-download-prefix/src/libigl-imgui-download-stamp${cfgdir}") # cfgdir has leading slash
endif()
