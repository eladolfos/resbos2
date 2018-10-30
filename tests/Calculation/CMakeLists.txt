# Build tests for calculations
add_executable(testCalculation test.cc 
    Asymptotic_test.cc
    DeltaSigma_test.cc
    Resummation_test.cc
    )
add_dependencies(testCalculation GTest)
target_link_libraries(testCalculation LINK_PUBLIC 
    gtestd 
    gtest_maind 
    gmockd 
    Resbos 
    ResbosUtilities 
    ResbosBeam 
    ResbosProcess 
    ResbosCalculation 
    #    fftw3_omp
    -lpthread)
add_test(testCalculation testCalculation)

