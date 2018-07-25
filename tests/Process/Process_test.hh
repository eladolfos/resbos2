#ifndef ELECTROWEAK_TEST_HH
#define ELECTROWEAK_TEST_HH

#include "gmock/gmock.h"
#include "Settings_test.hh"
#include "ResBos/Process.hh"

using ::testing::Return;
using ::testing::_;

class MockProcess : public ResBos::Process {
    public:
        // Mock Initialization function
        MOCK_METHOD2(Initialize, void(const IO::Settings&, const std::pair<Beam,Beam>));

        // Mock Information about the calculation
        MOCK_CONST_METHOD0(GetEW, Electroweak*());
        MOCK_CONST_METHOD0(GetPS, PhaseSpace*());
        MOCK_CONST_METHOD0(ECM, double());
        MOCK_CONST_METHOD1(GetPartons, Partons(int));
        MOCK_CONST_METHOD0(GetChannels, int());
        MOCK_CONST_METHOD0(GetInitState, InitialState());
        MOCK_CONST_METHOD1(GetBeam, Beam(int));
        MOCK_CONST_METHOD1(GetBeams, std::pair<Beam,Beam>());
        MOCK_CONST_METHOD1(
};

class ProcessTest : public ::testing::Test {
    protected:
        // Set-up work for each test
        virtual void SetUp() {}

        // Clean-up work for each test
        virtual void TearDown() {}

};


#endif

