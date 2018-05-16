include_directories(${RESBOS_SOURCE_DIR}/include)
add_library(ResbosUtilities "")
target_link_libraries(ResbosUtilities ${RESBOS_UTILITIES_LIBRARIES})
target_sources(ResbosUtilities
    PRIVATE
    ConfigParser.cc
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
