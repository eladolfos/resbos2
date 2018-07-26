#include "gtest/gtest.h"
#include "Process_test.hh"
#include "../ResBos_test.hh"
#include "../Utilities/Settings_test.hh"

std::vector<std::string> processes = {"DrellYan", "A0"};

TEST_F(ProcessTest, Registration) {
    for(auto process_str : processes) {
        auto process = Process::ProcessFactory::Create(process_str);
        EXPECT_TRUE(process -> IsRegistered());
    }
}
