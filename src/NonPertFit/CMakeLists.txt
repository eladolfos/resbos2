include_directories(${RESBOS_SOURCE_DIR}/include)
include_directories(${FITTING_INCLUDE_DIR})
add_executable(NonPertFit)
target_link_libraries(NonPertFit ${RESBOS_FITTING_LIBRARIES} ${LHAPDF_LIBRARY} ${Hoppet_LIBRARY} ${BAT_LIBRARY} ${ROOT_LIBRARIES} ResbosBeam ResbosCalculation ResbosProcess ResbosUtilities ResbosUser gzstream Threads::Threads)
target_sources(NonPertFit
    PRIVATE
    ../ResBos.cc
    NonPertFit.cc
    FitNonPert.cc
    Experiment.cc
    )

target_include_directories(NonPertFit PUBLIC ${RESBOS_SOURCE_DIR}/include)

install(TARGETS NonPertFit
        ARCHIVE DESTINATION lib
        LIBRARY DESTINATION lib
        RUNTIME DESTINATION bin)
