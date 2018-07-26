#ifndef PROCESS_TEST_HH
#define PROCESS_TEST_HH

#include "gmock/gmock.h"
#include "ResBos/Process.hh"

using ::testing::Return;
using ::testing::_;

typedef std::vector<std::pair<int,int>> Partons;

class MockProcess : public Process::Process {
    public:
        // Mock Information about the calculation
        MOCK_CONST_METHOD0(GetEW, Electroweak*());
        MOCK_CONST_METHOD0(GetPS, PhaseSpace*());
        MOCK_CONST_METHOD0(ECM, double());
        MOCK_METHOD0(InitPartons, void());
        MOCK_CONST_METHOD1(GetPartons, Partons(int));
        MOCK_CONST_METHOD0(GetChannels, int());
        MOCK_CONST_METHOD0(GetInitState, InitialState());

        // Mock information pertaining to the hard part and matrix element
        MOCK_CONST_METHOD0(GetNDim, int());
        MOCK_CONST_METHOD0(H1, double());
        MOCK_CONST_METHOD2(H2, double(const int, const double));
        MOCK_CONST_METHOD2(ME, double(std::vector<double>,std::vector<double>));
        MOCK_CONST_METHOD1(GetCoupling, double(const double));
        MOCK_CONST_METHOD4(CxFCxF, double(double,double,double,int));
        
};

class ProcessTest : public ::testing::Test {
    protected:
        // Set-up work for each test
        virtual void SetUp() {}

        // Clean-up work for each test
        virtual void TearDown() {}

        const std::vector<std::string> processes = {"DrellYan", "A0", "ZU", "ZD"};

};

class DrellYanTest : public ::testing::Test {
    protected:
        // Set-up work for each test
        virtual void SetUp() {
            processDY = Process::ProcessFactory::Create("DrellYan"); 
            processZU = Process::ProcessFactory::Create("ZU"); 
            processZD = Process::ProcessFactory::Create("ZD"); 
        }

        // Clean-up work for each test
        virtual void TearDown() {}

        std::unique_ptr<Process::Process> processDY, processZU, processZD;
};

class A0Test : public ::testing::Test {
    protected:
        // Set-up work for each test
        virtual void SetUp() {
            process = Process::ProcessFactory::Create("A0"); 
        }

        // Clean-up work for each test
        virtual void TearDown() {}

        std::unique_ptr<Process::Process> process;
};


#endif

