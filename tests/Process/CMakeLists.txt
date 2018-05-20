# Build tests for each process class
add_executable(testProcess test.cc testProcess.cc)
add_dependencies(testProcess GTest)
target_link_libraries(testProcess LINK_PUBLIC gtest gtest_main ResbosUtilities ResbosBeam ResbosProcess)
add_test(testProcess testProcess)
