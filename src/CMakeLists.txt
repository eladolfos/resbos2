set(CMAKE_CXX_STANDARD 11)

include_directories(${Resbos_SOURCE_DIR}/include)
add_library(resboslib "")
include_directories(${LHAPDF_INCLUDE_DIR})
include_directories(${Hoppet_INCLUDE_DIR})
include_directories(${ROOT_INCLUDE_DIR})
include_directories(${YODA_INCLUDE_DIR})
target_link_libraries(resboslib ${RESBOS_LIBRARIES} ${LHAPDF_LIBRARY} ${Hoppet_LIBRARY} gfortran)
target_sources(resboslib
    PRIVATE
    Asymptotic.cc
    Beam.cc
    ConfigParser.cc
    Convolution.cc
    Crossing.cc
    DeltaSigma.cc
    Electroweak.cc
    Event.cc
    FourVector.cc
    Grid2D.cc
    Grid3D.cc
    GridIO.cc
    Histogram.cc
    HoppetInterface.cc
    LHEF3.cc
    LHEFResBos.cc
    Log.cc
    Particle.cc
    Pdf.cc
    PhaseSpace.cc
    Process.cc
    ProcessList.cc
    Random.cc
    ResBos2.cc
    Resummation.cc
    Settings.cc
    ThreadPool.cc
    ThreeVector.cc
    Total.cc
    Utility.cc
    Variations.cc
    Vegas.cc
    )


target_include_directories(resboslib PUBLIC ${Resbos_SOURCE_DIR}/include)
add_executable(resbos main.cc)
target_link_libraries(resbos resboslib Threads::Threads)

include_directories(${Resbos_SOURCE_DIR}/include)
add_library(resbosfitlib "")
set_target_properties(resbosfitlib PROPERTIES DEFINE_SYMBOL FITTING)
include_directories(${LHAPDF_INCLUDE_DIR})
include_directories(${Hoppet_INCLUDE_DIR})
include_directories(${ROOT_INCLUDE_DIR})
include_directories(${YODA_INCLUDE_DIR})
target_link_libraries(resbosfitlib ${RESBOS_LIBRARIES} ${LHAPDF_LIBRARY} ${Hoppet_LIBRARY} gfortran)
target_sources(resbosfitlib
    PRIVATE
    Asymptotic.cc
    Beam.cc
    ConfigParser.cc
    Convolution.cc
    Crossing.cc
    DeltaSigma.cc
    Electroweak.cc
    Event.cc
    FourVector.cc
    Grid2D.cc
    Grid3D.cc
    GridIO.cc
    Histogram.cc
    HoppetInterface.cc
    LHEF3.cc
    LHEFResBos.cc
    Log.cc
    Particle.cc
    Pdf.cc
    PhaseSpace.cc
    Process.cc
    ProcessList.cc
    Random.cc
    ResBos2.cc
    Resummation.cc
    Settings.cc
    ThreadPool.cc
    ThreeVector.cc
    Total.cc
    Utility.cc
    Variations.cc
    Vegas.cc
    )
target_include_directories(resbosfitlib PUBLIC ${Resbos_SOURCE_DIR}/include)
