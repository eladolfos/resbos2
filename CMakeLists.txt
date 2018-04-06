cmake_minimum_required(VERSION 3.1.3)
project(Resbos)

# Policy to address @foo@ variable expansion
if(POLICY CMP0053)
    cmake_policy(SET CMP0053 NEW)
endif()

# Setup version numbers
set(Resbos_VERSION_MAJOR 2)
set(Resbos_VERSION_MINOR 0)
set(Resbos_VERSION_PATCH 0)
set(Resbos_VERSION "${Resbos_VERSION_MAJOR}.${Resbos_VERSION_MINOR}.${Resbos_VERSION_PATCH}")

set(Resbos_CMAKE_DIR "${Resbos_SOURCE_DIR}/CMake")
set(CMAKE_MODULE_PATH ${Resbos_CMAKE_DIR} ${CMAKE_MODULE_PATH})

include(${Resbos_CMAKE_DIR}/Utils.cmake)

add_custom_target(Resbos-build-install)

set(CMAKE_STANDARD_REQUIRED ON)
set(CMAKE_CXX_STANDARD 11)

#list(APPEND CMAKE_PREFIX_PATH $ENV{ROOTSYS})
#find_package(ROOT REQUIRED)
#include(${ROOT_USE_FILE})

set(THREADS_PREFER_PTHREAD_FLAG ON)
find_package(Threads REQUIRED)
find_package(LHAPDF REQUIRED)
find_package(Hoppet REQUIRED)

if(NOT Resbos_BUILD_INSTALL_PREFIX)
    set(Resbos_BUILD_INSTALL_PREFIX ${CMAKE_CURRENT_BINARY_DIR})
    set(Resbos_CONFIG_OUTPUT ${Resbos_BINARY_DIR}/ResbosConfig.cmake)
else()
    set(Resbos_CONFIG_OUTPUT ${Resbos_BUILD_INSTALL_PREFIX}/share/cmake/ResbosConfig.cmake)
endif()

set(Resbos_BUILD_DIR ${CMAKE_CURRENT_BINARY_DIR})
configure_file(
    ${Resbos_SOURCE_DIR}/ResbosConfig-version.cmake.in
    ${Resbos_BUILD_DIR}/ResbosConfig-version.cmake
    @ONLY IMMEDIATE)

# External projects are responsible for updating, so that Resbos can find dependent projects
set(Resbos_CONFIG_INPUT ${Resbos_BINARY_DIR}/ResbosConfig.cmake.in)
set(Resbos_BUILD_PREFIX ${CMAKE_CURRENT_BINARY_DIR}/build)

# Using Resbos_INSTALL_BUILD_DIR to define where Resbos_ROOT is at configure time
set(Resbos_INSTALL_BUILD_DIR ${Resbos_BUILD_INSTALL_PREFIX})
file(WRITE ${Resbos_CONFIG_INPUT} "
# Configuration file for the Resbos build
set(Resbos_VERSION ${Resbos_VERSION})
set(Resbos_ROOT @Resbos_INSTALL_BUILD_DIR@)
")

option(BUILD_SHARED_LIBS "Build shared libraries where possible." ON)
mark_as_advanced(BUILD_SHARED_LIBS)

include(Resbos-tarballs)
include(ExternalProject)

set(COMMON_CMAKE_ARGS
    -DCMAKE_INSTALL_PREFIX:PATH=${Resbos_BUILD_INSTALL_PREFIX}
    -DBUILD_SHARED_LIBS:BOOL=${BUILD_SHARED_LIBS}
    -DCMAKE_BUILD_TYPE=${CMAKE_BUILD_TYPE}
    -DCMAKE_PREFIX_PATH:PATH=${Resbos_BUILD_INSTALL_PREFIX}
    )

# Setup Resbos targets
set_property(DIRECTORY PROPERTY EP_STEP_TARGETS download)
foreach(source ${Resbos_external_sources})
    include(External_${source})
    set(Resbos_current_package ${source})
    add_dependencies(Download ${source}-download)

    if(TARGET ${source}-install)
        add_dependencies(Resbos-build-install ${source}-install)
        add_custom_command(TARGET Resbos-build-install
            COMMAND ${CMAKE_COMMAND} --build ${Resbos_BINARY_DIR} --target ${source}-install
            )
        set_target_properties(${source}-install PROPERTIES EXCLUDE_FROM_DEFAULT_BUILD True)
        set_target_properties(${source}-install PROPERTIES EXCLUDE_FROM_ALL True)
    endif()

    set(select_version_key ${source}_SELECT_VERSION)
    set(select_version_val ${${select_version_key}})
    if(select_version_val)
        file(APPEND ${Resbos_CONFIG_INPUT} "set(${select_version_key} ${select_version_val})")
    endif()
endforeach()

get_property(Resbos_INSTALL_STAMP_FILES GLOBAL PROPERTY Resbos_INSTALL_STAMP_FILES)
foreach(install_stamp_file ${Resbos_INSTALL_STAMP_FILES})
    remove_file_before(TARGET Resbos-build-install FILE ${install_stamp_file})
endforeach()

set(Resbos_ENABLE_ALL_PACKAGES FALSE CACHE BOOL "" FORCE)

configure_file(${Resbos_CONFIG_INPUT} ${Resbos_CONFIG_OUTPUT} @ONLY)

include_directories(${Resbos_BUILD_INSTALL_PREFIX}/include/ResBos)
link_directories(${Resbos_BUILD_INSTALL_PREFIX}/lib)

add_subdirectory(src)

