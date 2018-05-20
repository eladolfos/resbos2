# Build tests for calculations
add_executable(testCalculation test.cc testCalculation.cc)
add_dependencies(testCalculation GTest)
target_link_libraries(testCalculation LINK_PUBLIC gtest gtest_main ResbosUtilities ResbosBeam ResbosProcess ResbosCalculation)
add_test(testCalculation testCalculation)

