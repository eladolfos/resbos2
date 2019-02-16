# Build tests for calculations
add_executable(testCalculation test.cc 
    Asymptotic_test.cc
    DeltaSigma_test.cc
    Resummation_test.cc
    )
add_dependencies(testCalculation GTest)
if(USE-GZIP)
target_link_libraries(testCalculation LINK_PUBLIC 
    gtestd 
    gtest_maind 
    gmockd 
    Resbos 
    ResbosUtilities 
    ResbosBeam 
    ResbosProcess 
    ResbosUser
    ResbosCalculation 
    Threads::Threads
    ${Backtrace_LIBRARIES}
    dl
    gzstream)
else(USE-GZIP)
target_link_libraries(testCalculation LINK_PUBLIC 
    gtestd 
    gtest_maind 
    gmockd 
    Resbos 
    ResbosUtilities 
    ResbosBeam 
    ResbosProcess 
    ResbosUser
    ResbosCalculation 
    Threads::Threads
    ${Backtrace_LIBRARIES}
    dl)
endif(USE-GZIP)
add_test(testCalculation testCalculation)

