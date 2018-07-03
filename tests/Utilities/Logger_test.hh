#ifndef LOGGER_TEST_HH
#define LOGGER_TEST_HH

#include "gmock/gmock.h"
#include "ResBos/Logger.hh"

class LoggerTest : public ::testing::Test {
    protected:
        // Set-up work for each test
        virtual void SetUp() {}

        // Clean-up work for each test
        virtual void TearDown() {}
};

#endif
