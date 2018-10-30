# Build tests for calculations
add_executable(IntegrationTest test.cc 
    BeamCalculation.cc
    BeamUtility.cc
    ProcessCalculation.cc
    ResBosIntegration.cc
    )
add_dependencies(IntegrationTest GTest)
include_directories(${LHAPDF_INCLUDE_DIR})
include_directories(${Hoppet_INCLUDE_DIR})
target_link_libraries(IntegrationTest LINK_PUBLIC 
    gtestd 
    gtest_maind 
    gmockd 
    Resbos 
    ResbosUtilities 
    ResbosBeam 
    ResbosProcess 
    ResbosCalculation 
    ${LHAPDF_LIBRARY} 
    ${Hoppet_LIBRARY} 
    gfortran 
    #    fftw3_omp
    -lpthread)
add_test(IntegrationTest IntegrationTest)

