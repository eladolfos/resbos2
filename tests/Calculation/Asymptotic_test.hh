#ifndef ASYMPTOTIC_TEST_HH
#define ASYMPTOTIC_TEST_HH

#include "gmock/gmock.h"

class AsymptoticTest : public ::testing::Test {
    protected:
        // Set-up work for each test
        virtual void SetUp() {}

        // Clean-up work for each test
        virtual void TearDown() {}
};

#endif
