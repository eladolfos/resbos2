include(FetchContent)

# fmt
CPMFindPackage(
    NAME fmt
    GIT_TAG 12.0.0
    GITHUB_REPOSITORY fmtlib/fmt
)
if(NOT TARGET fmt::fmt)
add_library(fmt::fmt ALIAS fmt)
endif()

CPMAddPackage(
    NAME yaml-cpp
    GITHUB_REPOSITORY jbeder/yaml-cpp
    GIT_TAG 65c1c270dbe7eec37b2df2531d7497c4eea79aee
    OPTIONS
        "YAML_CPP_BUILD_TESTS OFF"
        "YAML_CPP_BUILD_CONTRIB OFF"
        "YAML_CPP_BUILD_TOOLS OFF"
)

# gtest
FetchContent_Declare(
    extern_gtest
    GIT_REPOSITORY "https://github.com/google/googletest.git"
    GIT_TAG "release-1.10.0"
)

FetchContent_GetProperties(extern_gtest)
if(NOT extern_gtest_POPULATED)
    FetchContent_Populate(extern_gtest)
    add_subdirectory(
        ${extern_gtest_SOURCE_DIR}
        ${extern_gtest_BINARY_DIR}
        EXCLUDE_FROM_ALL
    )
endif()
