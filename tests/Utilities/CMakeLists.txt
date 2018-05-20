# Build tests for Utilities
add_executable(testUtilities test.cc FourVector_test.cc)
add_dependencies(testUtilities GTest)
target_link_libraries(testUtilities LINK_PUBLIC gtestd gtest_maind gmockd ResbosUtilities)
add_test(testUtilities testUtilities)

