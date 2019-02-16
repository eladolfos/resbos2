# Build tests for each process class
add_executable(testProcess test.cc Process_test.cc)
add_dependencies(testProcess GTest)
include_directories(${LHAPDF_INCLUDE_DIR})
include_directories(${Hoppet_INCLUDE_DIR})
target_link_libraries(testProcess LINK_PUBLIC 
    gtestd 
    gtest_maind 
    gmockd 
    Resbos 
    ResbosUtilities 
    ResbosBeam 
    ResbosProcess 
    ResbosUser
    ${LHAPDF_LIBRARY} 
    ${Hoppet_LIBRARY} 
    ${Backtrace_LIBRARIES}
    gfortran 
    Threads::Threads
    dl)
add_test(testProcess testProcess)
