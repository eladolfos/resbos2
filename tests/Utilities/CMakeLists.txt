# Build tests for Utilities
add_executable(testUtilities 
    test.cc 
    Settings_test.cc
    FourVector_test.cc 
    ThreeVector_test.cc 
    Electroweak_test.cc 
    Grid2D_test.cc 
    Grid3D_test.cc
    PhaseSpace_test.cc 
    Random_test.cc 
    ThreadPool_test.cc 
    Utility_test.cc
    Vegas_test.cc 
    LHEF_test.cc
    )
add_dependencies(testUtilities GTest)
include_directories(${FFTW_INCLUDE_DIR})
target_link_libraries(testUtilities LINK_PUBLIC 
    gtestd 
    gtest_maind 
    gmockd 
    ResbosUtilities 
    ResbosUser
    Threads::Threads 
    ${Backtrace_LIBRARIES}
    dl
    )
add_test(testUtilities testUtilities)

