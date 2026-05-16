if(EXISTS "${CMAKE_CURRENT_LIST_DIR}/../finite-diff-1.0.2/CMakeLists.txt")
    add_subdirectory("${CMAKE_CURRENT_LIST_DIR}/../finite-diff-1.0.2" "finite-diff")
else()
    include(FetchContent)
    FetchContent_Declare(
        finite-diff
        GIT_REPOSITORY https://github.com/zfergus/finite-diff.git #git@github.com:zfergus/finite-diff.git
        GIT_TAG v1.0.2
        GIT_SHALLOW TRUE
    )
    FetchContent_MakeAvailable(finite-diff)
endif()