set(CMAKE_CXX_STANDARD 11)

#include_directories(${Resbos_SOURCE_DIR}/include)
list(APPEND CMAKE_PREFIX_PATH $ENV{ROOTSYS})
find_package(ROOT REQUIRED)
include(${ROOT_USE_FILE})

find_package(LHAPDF REQUIRED)
find_package(Hoppet REQUIRED)

include_directories(${Resbos_SOURCE_DIR}/include/ResBos)
add_library(resboslib "")
target_link_libraries(resboslib ${ROOT_LIBRARIES} ${LHAPDF_LIBRARY} ${Hoppet_LIBRARY} gfortran)
target_sources(resboslib
    PRIVATE
    Asymptotic.cc
    ConfigParser.cc
    Convolution.cc
    Crossing.cc
    DeltaSigma.cc
    Electroweak.cc
    Grid2D.cc
    Grid3D.cc
    GridIO.cc
    HoppetInterface.cc
    Pdf.cc
    PhaseSpace.cc
    Process.cc
    ProcessList.cc
    ResBos2.cc
    Resummation.cc
    Settings.cc
    ThreadPool.cc
    Total.cc
    Utility.cc
    Variations.cc
    Vegas.cc
    )


target_include_directories(resboslib PUBLIC ${Resbos_SOURCE_DIR}/include/ResBos)
add_executable(resbos main.cc)
target_link_libraries(resbos resboslib)
