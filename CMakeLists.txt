cmake_minimum_required(VERSION 3.9)
set(CMAKE_INSTALL_PREFIX ${CMAKE_CURRENT_BINARY_DIR})
set_property(GLOBAL PROPERTY FIND_LIBRARY_USE_LIB64_PATHS TRUE)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

project(RESBOS)

# Policy to address @foo@ variable expansion
if(POLICY CMP0053)
    cmake_policy(SET CMP0053 NEW)
endif()

# Use CPack to package the source
SET(CPACK_PACKAGE_DESCRIPTION_SUMMARY "ResBos2: Transverse Momentum Resummation Event Generator")
SET(CPACK_PACKAGE_VENDOR "Joshua Isaacson")
SET(CPACK_PACKAGE_DESCRIPTION_FILE "${CMAKE_CURRENT_SOURCE_DIR}/README.md")
SET(CPACK_RESOURCE_FILE_LICENSE "${CMAKE_CURRENT_SOURCE_DIR}/LICENSE")
SET(CPACK_PACKAGE_VERSION_MAJOR "2")
SET(CPACK_PACKAGE_VERSION_MINOR "0")
SET(CPACK_PACKAGE_VERSION_PATCH "0")
SET(CPACK_PACKAGE_INSTALL_DIRECTORY "CMake ${CMake_VERSION_MAJOR}.${CMake_VERSION_MINOR}")
set(CPACK_SOURCE_IGNORE_FILES "${CMAKE_SOURCE_DIR}/build*;${CMAKE_SOURCE_DIR}/.git/;${CMAKE_SOURCE_DIR}/_build;${CMAKE_SOURCE_DIR}/buildBin;${CMAKE_SOURCE_DIR}/buildFit;${CMAKE_SOURCE_DIR}/buildROOT;${CMAKE_SOURCE_DIR}/buildYODA;${CMAKE_SOURCE_DIR}/buildPython;${CMAKE_SOURCE_DIR}/NonPert;${CMAKE_SOURCE_DIR}/.gitignore;${CMAKE_SOURCE_DIR}/.gitlab-ci.yml")
include(CPack)

# Setup version numbers
set(RESBOS_VERSION_MAJOR 2)
set(RESBOS_VERSION_MINOR 0)
set(RESBOS_VERSION_PATCH 0)
set(RESBOS_VERSION "${RESBOS_VERSION_MAJOR}.${RESBOS_VERSION_MINOR}.${RESBOS_VERSION_PATCH}")

set(RESBOS_CMAKE_DIR "${RESBOS_SOURCE_DIR}/CMake")
list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/CMake")

set(RESBOS_DOWNLOAD_DIR ${RESBOS_SOURCE_DIR}/Downloads CACHE PATH
    "Directory to download tarballs into.")

# Set default build type if none set
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    MESSAGE(STATUS "No build type selected, defaulting to Release")
    set(CMAKE_BUILD_TYPE "Release" CACHE STRING "Build type (default Release)" FORCE)
    set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS "Debug" "Release" "MinSizeRel" "RelWithDebInfo")
endif()

# Options
option(USE-ROOT "Enable histogramming with ROOT" OFF)
option(USE-YODA "Enable histogramming with YODA" OFF)
option(USE-GZIP "Enable the use of gzip for reading and writing gzip files" OFF)
option(USE-MPI "Enable the use of MPI" OFF)
option(USE-OPENMP "Enable the use of OpenMP" OFF)
option(USE-FFTW "Enable the use of FFTW for convolutions" OFF)
option(PYEXT "Compile the python extension to ResBos" OFF)
option(PROFILING "Enable profiling of the code. Requires gprof" OFF)
option(FITTING "Enable Nonpert fittings" OFF)
if(FITTING AND NOT USE-ROOT) 
    MESSAGE(FATAL_ERROR  "Non-perturbative fitting requires ROOT libraries")
endif(FITTING AND NOT USE-ROOT)


include(${RESBOS_CMAKE_DIR}/Utils.cmake)
include(FindPkgConfig)

add_custom_target(Download)
add_custom_target(Resbos-build-install)

set(CMAKE_STANDARD_REQUIRED ON)
set(CMAKE_CXX_STANDARD 11)
set(CMAKE_CXX_FLAGS "-Wall -Wextra")
set(CMAKE_CXX_FLAGS_DEBUG "-g")
if(CMAKE_CXX_COMPILER_ID MATCHES GNU) 
    set(CMAKE_CXX_FLAGS_DEBUG "-fprofile-arcs -ftest-coverage -g")
endif()
set(CMAKE_CXX_FLAGS_RELEASE "-O3 -DNDEBUG")

if(USE-ROOT)
    MESSAGE(STATUS "Building with ROOT histograms")
    list(APPEND CMAKE_PREFIX_PATH $ENV{ROOTSYS})
    find_package(ROOT)
    if(NOT ROOT_FOUND)
        message(FATAL_ERROR "Failed to find ROOT environment"
            " (use -DUSE-ROOT=OFF if you didn't want to build with ROOT).")
    endif(NOT ROOT_FOUND)
    include(${ROOT_USE_FILE})
    set(RESBOS_LIBRARIES ${RESBOS_LIBRARIES} ${ROOT_LIBRARIES})
    string(REPLACE "." ";" VERSION_LIST ${ROOT_VERSION})
    list(GET VERSION_LIST 0 ROOT_MAJOR_VERSION)
    MESSAGE(STATUS "ROOT VERSION: ${ROOT_VERSION}")
    if(${ROOT_MAJOR_VERSION} EQUAL 6)
        add_definitions(-DROOT6)
    elseif(${ROOT_MAJOR_VERSION} EQUAL 5)
        add_definitions(-DROOT5)
    endif(${ROOT_MAJOR_VERSION} EQUAL 6)
    if(${ROOT_CXX_FLAGS} MATCHES "[std=c++14]+")
        MESSAGE(STATUS "ROOT Build with c++14")
        MESSAGE(STATUS "Checking for c++14")
        set(CMAKE_CXX_STANDARD 14)
    elseif(${ROOT_CXX_FLAGS} MATCHES "[std=c++17]+")
        MESSAGE(STATUS "ROOT Build with c++17")
        MESSAGE(STATUS "Checking for c++17")
        set(CMAKE_CXX_STANDARD 17)
    endif()
    add_definitions(-DHAVE_ROOT)
else(USE-ROOT)
    MESSAGE(STATUS "Building ResBos without ROOT.")
endif(USE-ROOT)

if(USE-YODA)
    MESSAGE(STATUS "Building with YODA histograms.")
    find_package(YODA)
    if(NOT YODA_FOUND)
        message(FATAL_ERROR "Failed to find YODA environment"
            " (use -DUSE-YODA=OFF if you didn't want to build with YODA).")
    endif(NOT YODA_FOUND)
    add_definitions(-DHAVE_YODA)
    set(RESBOS_LIBRARIES ${RESBOS_LIBRARIES} ${YODA_LIBRARY})
else(USE-YODA)
    message(STATUS "Building ResBos without YODA.")
endif(USE-YODA)

if(USE-GZIP)
    MESSAGE(STATUS "Building with GZIP capabilities")
    find_package(ZLIB)
    if(NOT ZLIB_FOUND)
        message(FATAL_ERROR "Failed to find GZIP"
            " (use -DUSE-GZIP=OFF if you didn't want to build with GZIP).")
    endif(NOT ZLIB_FOUND)
    add_definitions(-DHAVE_GZIP)
    set(RESBOS_LIBRARIES ${RESBOS_LIBRARIES} ZLIB::ZLIB)
else(USE-GIP)
    MESSAGE(STATUS "Building without GZIP support")
endif(USE-GZIP)

if(USE-MPI)
    MESSAGE(STATUS "Building ResBos with MPI")
    find_package(MPI)
    if(NOT MPI_FOUND)
        message(FATAL_ERROR "Failed to find MPI"
            " (use -DUSE-MPI=OFF if you didn't want to build with MPI).")
    endif(NOT MPI_FOUND)
    add_definitions(-DUSING_MPI)
    set(RESBOS_LIBRARIES ${RESBOS_LIBRARIES} MPI::MPI_C)
else(USE-MPI)
    message(STATUS "Building ResBos without MPI")
endif(USE-MPI)

if(PROFILING)
    MESSAGE(STATUS "Building with profiling support")
    find_package(Gperftools)
    set(RESBOS_LIBRARIES ${RESBOS_LIBRARIES} ${GPERFTOOLS_LIBRARIES})
endif(PROFILING)

if(FITTING)
    MESSAGE(STATUS "Looking for BAT Libraries")
    find_package(BAT)
    if(NOT BAT_FOUND)
        message(FATAL_ERROR "Failed to find BAT environment"
            " (use -DFITTING=OFF if you didn't want to build with Fitting functionality.")
    endif(NOT BAT_FOUND)
    add_definitions(-DFITTING)
    set(RESBOS_BAT_LIBRARIES ${RESBOS_BAT_LIBRARIES} ${BAT_LIBRARY} ${ROOT_LIBRARIES})
endif(FITTING)

# Initialize pthreads information
set(THREADS_PREFER_PTHREAD_FLAG ON)
find_package(Threads REQUIRED)
set(RESBOS_LIBRARIES ${RESBOS_LIBRARIES} Threads::Threads)

# Initialize LHAPDF information
find_package(LHAPDF REQUIRED)
set(RESBOS_LIBRARIES ${RESBOS_LIBRARIES} ${LHAPDF_LIBRARY}) 

# Initialize Hoppet information
find_package(Hoppet REQUIRED)

# FFTW initialization
if(USE-FFTW)
    find_package(FFTW REQUIRED)
endif(USE-FFTW)

# Check if python extension is asked for
if(PYEXT)
    FIND_PACKAGE(SWIG REQUIRED)
    INCLUDE(UseSWIG)

    FIND_PACKAGE(Python COMPONENTS Development REQUIRED)
endif(PYEXT)

# Find backtrace libraries
find_package(Backtrace)
set(RESBOS_LIBRARIES ${RESBOS_LIBRARIES} ${Backtrace_LIBRARIES})

# Logging settings
add_definitions(-DLOGURU_WITH_STREAMS=1)
add_definitions(-DLOGURU_UNSAFE_SIGNAL_HANDLER=0)

# Optionally search for OpenMP
if(USE-OPENMP)
    find_package(OpenMP)
    if(OPENMP_FOUND)
        set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} ${OpenMP_C_FLAGS}")
        set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${OpenMP_CXX_FLAGS}")
        set(CMAKE_EXE_FLAGS "${CMAKE_EXE_FLAGS} ${OpenMP_EXE_FLAGS}")
    endif(OPENMP_FOUND)
endif(USE-OPENMP)

if(NOT RESBOS_BUILD_INSTALL_PREFIX)
    set(RESBOS_BUILD_INSTALL_PREFIX ${CMAKE_CURRENT_BINARY_DIR})
    set(RESBOS_CONFIG_OUTPUT ${RESBOS_BINARY_DIR}/ResbosConfig.cmake)
else()
    set(RESBOS_CONFIG_OUTPUT ${RESBOS_BUILD_INSTALL_PREFIX}/share/cmake/ResbosConfig.cmake)
endif()

set(RESBOS_BUILD_DIR ${CMAKE_CURRENT_BINARY_DIR})
configure_file(
    ${RESBOS_SOURCE_DIR}/ResbosConfig-version.cmake.in
    ${RESBOS_BUILD_DIR}/ResbosConfig-version.cmake
    @ONLY IMMEDIATE)

# Add in location of data files to HiggsBranching.hh
configure_file(
    ${RESBOS_SOURCE_DIR}/include/ResBos/HiggsBranching.hh.in
    ${RESBOS_SOURCE_DIR}/include/ResBos/HiggsBranching.hh
    @ONLY IMMEDIATE)

# External projects are responsible for updating, so that RESBOS can find dependent projects
set(RESBOS_CONFIG_INPUT ${RESBOS_BINARY_DIR}/ResbosConfig.cmake.in)
set(RESBOS_BUILD_PREFIX ${CMAKE_CURRENT_BINARY_DIR}/build)

# Using RESBOS_INSTALL_BUILD_DIR to define where RESBOS_ROOT is at configure time
set(RESBOS_INSTALL_BUILD_DIR ${RESBOS_BUILD_INSTALL_PREFIX})
file(WRITE ${RESBOS_CONFIG_INPUT} "
# Configuration file for the RESBOS build
set(RESBOS_VERSION ${RESBOS_VERSION})
set(RESBOS_ROOT @RESBOS_INSTALL_BUILD_DIR@)
")

option(BUILD_SHARED_LIBS "Build shared libraries where possible." ON)
mark_as_advanced(BUILD_SHARED_LIBS)

include(Resbos-tarballs)
include(ExternalProject)

set(COMMON_CMAKE_ARGS
    -DCMAKE_INSTALL_PREFIX:PATH=${RESBOS_BUILD_INSTALL_PREFIX}
    -DBUILD_SHARED_LIBS:BOOL=${BUILD_SHARED_LIBS}
    -DCMAKE_BUILD_TYPE=${CMAKE_BUILD_TYPE}
    -DCMAKE_PREFIX_PATH:PATH=${RESBOS_BUILD_INSTALL_PREFIX}
    -DCMAKE_INSTALL_LIBDIR=lib
    )

# Setup RESBOS targets
set_property(DIRECTORY PROPERTY EP_STEP_TARGETS download)
foreach(source ${RESBOS_external_sources})
    include(External_${source})
    set(RESBOS_current_package ${source})
    add_dependencies(Download ${source}-download)

    if(TARGET ${source}-install)
        add_dependencies(RESBOS-build-install ${source}-install)
        add_custom_command(TARGET RESBOS-build-install
            COMMAND ${CMAKE_COMMAND} --build ${RESBOS_BINARY_DIR} --target ${source}-install
            )
        set_target_properties(${source}-install PROPERTIES EXCLUDE_FROM_DEFAULT_BUILD True)
        set_target_properties(${source}-install PROPERTIES EXCLUDE_FROM_ALL True)
    endif()

    set(select_version_key ${source}_SELECT_VERSION)
    set(select_version_val ${${select_version_key}})
    if(select_version_val)
        file(APPEND ${RESBOS_CONFIG_INPUT} "set(${select_version_key} ${select_version_val})")
    endif()
endforeach()

get_property(RESBOS_INSTALL_STAMP_FILES GLOBAL PROPERTY RESBOS_INSTALL_STAMP_FILES)
foreach(install_stamp_file ${RESBOS_INSTALL_STAMP_FILES})
    remove_file_before(TARGET RESBOS-build-install FILE ${install_stamp_file})
endforeach()

SET(CMAKE_INSTALL_RPATH "$ORIGIN/../lib")
SET(CMAKE_INSTALL_RPATH_USE_LINK_PATH TRUE)

set(RESBOS_ENABLE_ALL_PACKAGES FALSE CACHE BOOL "" FORCE)

configure_file(${RESBOS_CONFIG_INPUT} ${RESBOS_CONFIG_OUTPUT} @ONLY)

include_directories(${RESBOS_BUILD_INSTALL_PREFIX}/include)
link_directories(${RESBOS_BUILD_INSTALL_PREFIX}/lib)

# Create needed directories for storing ConvGrids and Grids
file(MAKE_DIRECTORY ${RESBOS_BUILD_DIR}/ConvGrids)
file(MAKE_DIRECTORY ${RESBOS_BUILD_DIR}/Grids)

# Copy over default resbos.config file
configure_file(resbos.config resbos.config COPYONLY)

add_subdirectory(src)
if(CMAKE_BUILD_TYPE MATCHES DEBUG)
    MESSAGE(STATUS "Enabling tests")
    enable_testing()
    add_subdirectory(tests)
endif()
