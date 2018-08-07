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
        MOCK_METHOD1(SetProcess,void(std::shared_ptr<::ResBos::Process>));
        MOCK_CONST_METHOD0(GetProcess,std::shared_ptr<::ResBos::Process>());
        MOCK_CONST_METHOD2(H,double(const int&,const double&));
        
        // Mock Setting interface
        MOCK_METHOD1(SetSettings,void(IO::Settings*));
        MOCK_CONST_METHOD0(GetSettings,IO::Settings*());

        // Mock Beam interface
        MOCK_METHOD1(SetBeams,void(std::pair<Beam::Beam*,Beam::Beam*>));
        MOCK_CONST_METHOD0(GetBeams,std::pair<Beam::Beam*,Beam::Beam*>());
        MOCK_CONST_METHOD0(GetECM,double());
        MOCK_CONST_METHOD1(GetAlpi,double(const double));
        MOCK_CONST_METHOD1(GetNF,int(const double&));

        // Mock Calculation interface
        MOCK_METHOD1(SetCalculation,void(std::shared_ptr<::ResBos::Calculation>));
        MOCK_CONST_METHOD0(GetCalculation,std::shared_ptr<::ResBos::Calculation>());
};

#endif
