include(FetchContent)

# fmt
FetchContent_Declare(
    extern_fmt

    GIT_REPOSITORY "https://github.com/fmtlib/fmt.git"
    GIT_TAG "6.1.2"
)

FetchContent_GetProperties(extern_fmt)
if(NOT extern_fmt_POPULATED)
    FetchContent_Populate(extern_fmt)
    add_subdirectory(
        ${extern_fmt_SOURCE_DIR}
        ${extern_fmt_BINARY_DIR}
    )
endif()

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
