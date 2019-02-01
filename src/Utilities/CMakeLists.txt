include_directories(${RESBOS_SOURCE_DIR}/include)
include_directories(${ROOT_INCLUDE_DIR})
include_directories(${YODA_INCLUDE_DIR})
#include_directories(${FFTW_INCLUDE_DIR})

get_directory_property( DirDefs DIRECTORY ${CMAKE_SOURCE_DIR} COMPILE_DEFINITIONS )
foreach( d ${DirDefs} )
    message( STATUS "Found Define: " ${d} )
endforeach()
message( STATUS "DirDefs: " ${DirDefs} )

add_library(ResbosUtilities "")
target_link_libraries(ResbosUtilities LINK_PUBLIC 
    ${RESBOS_LIBRARIES}
    #    ${FFTW_LIBRARY}
    )
target_sources(ResbosUtilities
    PRIVATE
    ConfigParser.cc
    Cuts.cc
    Electroweak.cc
    Event.cc
    FourVector.cc
    Grid2D.cc
    Grid3D.cc
    GridIO.cc
    Histogram.cc
    LHEF3.cc
    LHEFResBos.cc
    Log.cc
    Particle.cc
    PhaseSpace.cc
    Random.cc
    Settings.cc
    ThreadPool.cc
    ThreeVector.cc
    Utility.cc
    Vegas.cc
    )

target_include_directories(ResbosUtilities PUBLIC ${RESBOS_SOURCE_DIR}/include)

install(TARGETS ResbosUtilities
        ARCHIVE DESTINATION lib
        LIBRARY DESTINATION lib
        RUNTIME DESTINATION bin)
