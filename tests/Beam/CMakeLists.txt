# Build tests for the Beam functions
add_executable(testBeam test.cc testBeam.cc)
add_dependencies(testBeam GTest)
target_link_libraries(testBeam LINK_PUBLIC gtest gtest_main ResbosUtilities ResbosBeam)
add_test(testBeam testBeam)
