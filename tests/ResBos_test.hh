#ifndef RESBOS_TEST_HH
#define RESBOS_TEST_HH

#include "gmock/gmock.h"
#include "ResBos/ResBos.hh"
#include "ResBos/Process.hh"
#include "ResBos/Settings.hh"
#include "ResBos/Calculation.hh"
#include "ResBos/Beam.hh"

class MockResBos : public ResBos::ResBos {
    public:
        // Mock ResBos driver functions
        MOCK_CONST_METHOD0(GetXSect,std::function<double(double*, double)>());
        MOCK_CONST_METHOD2(XSect,double(double*,double));

        // Mock Process interface
        MOCK_METHOD1(SetProcess,void(::ResBos::Process*));
        MOCK_CONST_METHOD0(GetProcess,::ResBos::Process*());
        MOCK_CONST_METHOD2(GetH,double(int,double));
        MOCK_CONST_METHOD0(GetH1,double());
        MOCK_CONST_METHOD2(GetH2,double(const int, const double));
        MOCK_CONST_METHOD2(ME,double(const std::vector<double>, const std::vector<double>));
        MOCK_CONST_METHOD1(GetCoupling,double(const double));
        MOCK_CONST_METHOD3(GetCxFCxF,double(const double, const double, const double));
        
        // Mock Setting interface
        MOCK_METHOD1(SetSettings,void(IO::Settings*));
        MOCK_CONST_METHOD0(GetSettings,IO::Settings*());
        MOCK_CONST_METHOD1(KeyExists,bool(const std::string));

        // Mock Beam interface
        MOCK_METHOD1(SetBeams,void(std::pair<Beam::Beam*,Beam::Beam*>));
        MOCK_CONST_METHOD0(GetBeams,std::pair<Beam::Beam*,Beam::Beam*>());
        MOCK_CONST_METHOD0(GetECM,double());
        MOCK_CONST_METHOD1(GetAlpi,double(const double));
        MOCK_CONST_METHOD1(GetNF,double(const double));

        // Mock Calculation interface
        MOCK_CONST_METHOD0(GetA1,double());
        MOCK_CONST_METHOD1(GetA2,double(int));
        MOCK_CONST_METHOD1(GetA3,double(int));
        MOCK_CONST_METHOD1(GetB1,double(int));
        MOCK_CONST_METHOD1(GetB2,double(int));
        MOCK_CONST_METHOD1(GetB3,double(int));
//        MOCK_METHOD1(SetCalculation,void(Calculation*));
//        MOCK_CONST_METHOD0(GetCalculation,Calculation*());
        MOCK_CONST_METHOD3(GetCalc,std::vector<double>(double,double,double));
};

#endif
