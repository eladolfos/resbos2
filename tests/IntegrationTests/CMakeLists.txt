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
if(USE-GZIP)
target_link_libraries(IntegrationTest LINK_PUBLIC 
    gtestd 
    gtest_maind 
    gmockd 
    Resbos 
    ResbosUser
    ResbosUtilities 
    ResbosBeam 
    ResbosProcess 
    ResbosCalculation 
    ${LHAPDF_LIBRARY} 
    ${Hoppet_LIBRARY} 
    ${Backtrace_LIBRARIES}
    gfortran 
    Threads::Threads
    dl
    gzstream
)
else(USE-GZIP)
target_link_libraries(IntegrationTest LINK_PUBLIC 
    gtestd 
    gtest_maind 
    gmockd 
    Resbos 
    ResbosUser
    ResbosUtilities 
    ResbosBeam 
    ResbosProcess 
    ResbosCalculation 
    ${LHAPDF_LIBRARY} 
    ${Hoppet_LIBRARY} 
    ${Backtrace_LIBRARIES}
    gfortran 
    Threads::Threads
    dl
)
endif(USE-GZIP)
target_compile_options(IntegrationTest PUBLIC -O3)
add_test(IntegrationTest IntegrationTest)

