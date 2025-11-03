add_executable(NonPertFit)
find_package(OpenMP)
target_sources(NonPertFit
    PRIVATE
    ../ResBos.cc
    NonPertFit.cc
    FitNonPert.cc
    Experiment.cc
    Dataset.cc
    )
target_include_directories(NonPertFit PUBLIC ${yaml-cpp_INCLUDE_DIRS})
target_link_libraries(NonPertFit PRIVATE project_options project_warnings project_addons fitting
                                 PUBLIC ResbosBeam ResbosCalculation ResbosProcess ResbosUtilities
                                        ResbosUser Threads::Threads OpenMP::OpenMP_CXX yaml-cpp
                                        Eigen3::Eigen)

install(TARGETS NonPertFit
        ARCHIVE DESTINATION lib
        LIBRARY DESTINATION lib
        RUNTIME DESTINATION bin)

