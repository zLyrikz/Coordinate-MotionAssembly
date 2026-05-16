# Distributed under the OSI-approved MIT License.  See accompanying
# file LICENSE or https://github.com/Crascit/DownloadProject for details.

cmake_minimum_required(VERSION 3.5)

project(libigl-imgui-download NONE)

include(ExternalProject)
ExternalProject_Add(libigl-imgui-download
                    TLS_VERIFY;OFF;GIT_CONFIG;advice.detachedHead=false;GIT_REPOSITORY;https://github.com/libigl/libigl-imgui.git;GIT_TAG;99f0643089b19f6daf5b3efd9544a65c9a851966
                    SOURCE_DIR          "F:/yukun/project/Non-sequentialAssembly/SourceCode/OpenSource/ext/libigl/cmake/../external/libigl-imgui"
                    BINARY_DIR          "F:/yukun/project/Non-sequentialAssembly/SourceCode/OpenSource/build/config-check/libigl-imgui-build"
                    CONFIGURE_COMMAND   ""
                    BUILD_COMMAND       ""
                    INSTALL_COMMAND     ""
                    TEST_COMMAND        ""
)
