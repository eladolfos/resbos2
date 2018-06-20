#include "Process.hh"
#include "Settings.hh"
#include "Enums.hh"
#include "Electroweak.hh"
#include "QCDConst.hh"

void Process::Process::Initialize(IO::Settings &s) {
    ecm = s.GetSetting<double>("ECM");
    SetInitState();
    ew = new Electroweak(s);
    std::string beamStr = s.GetSetting<std::string>("Beam");
    if(beamStr.compare("ppb") == 0) beam = Beam::ppb;
    else if(beamStr.compare("pp") == 0) beam = Beam::pp;
    else throw std::runtime_error("Process: Invalid beam choice. Check manual for valid options.");
}

Process::DrellYan::DrellYan(IO::Settings &s) {
    // General Initialization for all process
    Initialize(s);
    nChannels = 2;

    // Process specific initialization
//    mz = s.GetSetting<double>("MZ");
//    mw = s.GetSetting<double>("MW");
//    double cws = mw*mw/mz/mz;
//    double sws = 1 - cws;
//    double aem = sqrt(2.0)*mw*mw*GMU*sws/M_PI;
//    double acoupl=2.0*M_PI*aem;
//    double zcoupl=M_PI*aem/sws/cws;
//    double wcoupl=sqrt(2.0)*mw*mw*GMU/2.0;
//    double sw2_eff=1-mw*mw/(mz*mz);

//    ps.SetECM(ecm);
//    ps.SetNPrimaryPart(2);
//    ps.SetIMonte(2);
//    ps.SetIQt(0);
//    std::vector<double> Mass = {mz,0,0};
//    ps.SetMass(Mass);
//    ps.SetQRange(s -> GetSetting<double>("Qmin"), s -> GetSetting<double>("Qmax"));
//    ps.SetQtRange(s -> GetSetting<double>("Qtmin"), s -> GetSetting<double>("Qtmax"));

    double gvu=2*(0.5)-4*2.0/3.0*abs(GetEW()->GetSW2());
    double gvd=2*(-0.5)-4*(-1.0/3.0)*abs(GetEW()->GetSW2());
    double gvl=2*(-0.5)-4*(-1.0)*abs(GetEW()->GetSW2());
    double gau=-1;
    double gad=1.0;
    double gal=1.0;
    gvu=gvu/2.0; 
    gvd=gvd/2.0;
    gvl=gvl/2.0;
    gau=gau/2.0;
    gad=gad/2.0;
    gal=gal/2.0;

    double FAC = sqrt(abs(GetEW()->GetZCoupl()));
    double FAC_A = sqrt(2.0*abs(GetEW()->GetACoupl()))/2.0;

    double EL_Z = (gvl-gal)*FAC/2.0;
    double ER_Z = (gvl+gal)*FAC/2.0;

    double QL_Z1 = (gvu-gau)*FAC/2.0; 
    double QR_Z1 = (gvu+gau)*FAC/2.0;
    double QL_Z2 = (gvd-gad)*FAC/2.0;
    double QR_Z2 = (gvd+gad)*FAC/2.0;

    double QL_A1 = (2.0/3.0)*FAC_A;
    double QR_A1 = (2.0/3.0)*FAC_A;
    double QL_A2 = (-1.0/3.0)*FAC_A;
    double QR_A2 = (-1.0/3.0)*FAC_A;
    double EL_A = -1.0*FAC_A;
    double ER_A = -1.0*FAC_A;

    // 0 corresponds to up-type quarks, 1 corresponds to down-type quarks
    CAA_E[0] = ( QL_A1*QL_A1 + QR_A1*QR_A1 )*( EL_A*EL_A + ER_A*ER_A ); 
    CAA_O[0] = ( QL_A1*QL_A1 - QR_A1*QR_A1 )*( EL_A*EL_A - ER_A*ER_A );
    CZZ_E[0] = ( QL_Z1*QL_Z1 + QR_Z1*QR_Z1 )*( EL_Z*EL_Z + ER_Z*ER_Z );
    CZZ_O[0] = ( QL_Z1*QL_Z1 - QR_Z1*QR_Z1 )*( EL_Z*EL_Z - ER_Z*ER_Z );
    CZA_E[0] = ( QL_Z1*QL_A1 + QR_Z1*QR_A1 )*( EL_Z*EL_A + ER_Z*ER_A );
    CZA_O[0] = ( QL_Z1*QL_A1 - QR_Z1*QR_A1 )*( EL_Z*EL_A - ER_Z*ER_A );
    CAA_E[1] = ( QL_A2*QL_A2 + QR_A2*QR_A2 )*( EL_A*EL_A + ER_A*ER_A );
    CAA_O[1] = ( QL_A2*QL_A2 - QR_A2*QR_A2 )*( EL_A*EL_A - ER_A*ER_A );
    CZZ_E[1] = ( QL_Z2*QL_Z2 + QR_Z2*QR_Z2 )*( EL_Z*EL_Z + ER_Z*ER_Z );
    CZZ_O[1] = ( QL_Z2*QL_Z2 - QR_Z2*QR_Z2 )*( EL_Z*EL_Z - ER_Z*ER_Z );
    CZA_E[1] = ( QL_Z2*QL_A2 + QR_Z2*QR_A2 )*( EL_Z*EL_A + ER_Z*ER_A );
    CZA_O[1] = ( QL_Z2*QL_A2 - QR_Z2*QR_A2 )*( EL_Z*EL_A - ER_Z*ER_A );
}

typedef std::vector<std::pair<int,int>> Partons;
Partons Process::DrellYan::GetPartons(int i) {
    Partons partons;
    if(i==0) {
        partons.push_back(std::make_pair(2,-2));
        partons.push_back(std::make_pair(4,-4));
    } else if(i==1) {
        partons.push_back(std::make_pair(1,-1));
        partons.push_back(std::make_pair(3,-3));
        partons.push_back(std::make_pair(5,-5));
    }
    return partons;
}

double Process::DrellYan::H1() const { 
    return QCD::CF*(QCD::pi2/2.0-4); 
}

double Process::DrellYan::H2(const int nf, const double Q) const {
    return QCD::CF*QCD::CA*(59.0*QCD::ZETA3/18.0-1535.0/192.0+215.0*QCD::pi2/216.0-pow(QCD::pi2,2)/240.0)
         + 0.25*QCD::CF*QCD::CF*(-15*QCD::ZETA3+511.0/16.0-67*QCD::pi2/12.0+17*pow(QCD::pi2,2)/45.0)
         + QCD::CF*nf/864.0*(192*QCD::ZETA3+1143-152*QCD::pi2);
}

double Process::Wpm::H1() const { 
    return QCD::CF*(QCD::pi2/2.0-4); 
}

double Process::Wpm::H2(const int nf, const double Q) const {
    return QCD::CF*QCD::CA*(59.0*QCD::ZETA3/18.0-1535.0/192.0+215.0*QCD::pi2/216.0-pow(QCD::pi2,2)/240.0)
         + 0.25*QCD::CF*QCD::CF*(-15*QCD::ZETA3+511.0/16.0-67*QCD::pi2/12.0+17*pow(QCD::pi2,2)/45.0)
         + QCD::CF*nf/864.0*(192*QCD::ZETA3+1143-152*QCD::pi2);
}

Process::Wp::Wp(IO::Settings &s) {
    // General Initialization for all process
    Initialize(s);
    nChannels = 2;

    // Process specific initialization
//    mz = s.GetSetting<double>("MZ");
//    mw = s.GetSetting<double>("MW");
//    double cws = mw*mw/mz/mz;
//    double sws = 1 - cws;
//    double aem = sqrt(2.0)*mw*mw*GMU*sws/M_PI;
//    double acoupl=2.0*M_PI*aem;
//    double zcoupl=M_PI*aem/sws/cws;
//    double wcoupl=sqrt(2.0)*mw*mw*GMU/2.0;
//    double sw2_eff=1-mw*mw/(mz*mz);

//    ps.SetECM(ecm);
//    ps.SetNPrimaryPart(2);
//    ps.SetIMonte(2);
//    ps.SetIQt(0);
//    std::vector<double> Mass = {mz,0,0};
//    ps.SetMass(Mass);
//    ps.SetQRange(s -> GetSetting<double>("Qmin"), s -> GetSetting<double>("Qmax"));
//    ps.SetQtRange(s -> GetSetting<double>("Qtmin"), s -> GetSetting<double>("Qtmax"));

    double gvu=2*(0.5)-4*2.0/3.0*abs(GetEW()->GetSW2());
    double gvd=2*(-0.5)-4*(-1.0/3.0)*abs(GetEW()->GetSW2());
    double gvl=2*(-0.5)-4*(-1.0)*abs(GetEW()->GetSW2());
    double gau=-1;
    double gad=1.0;
    double gal=1.0;
    gvu=gvu/2.0; 
    gvd=gvd/2.0;
    gvl=gvl/2.0;
    gau=gau/2.0;
    gad=gad/2.0;
    gal=gal/2.0;

    double FAC = sqrt(abs(GetEW()->GetZCoupl()));
    double FAC_A = sqrt(2.0*abs(GetEW()->GetACoupl()))/2.0;

    double EL_Z = (gvl-gal)*FAC/2.0;
    double ER_Z = (gvl+gal)*FAC/2.0;

    double QL_Z1 = (gvu-gau)*FAC/2.0; 
    double QR_Z1 = (gvu+gau)*FAC/2.0;
    double QL_Z2 = (gvd-gad)*FAC/2.0;
    double QR_Z2 = (gvd+gad)*FAC/2.0;

    double QL_A1 = (2.0/3.0)*FAC_A;
    double QR_A1 = (2.0/3.0)*FAC_A;
    double QL_A2 = (-1.0/3.0)*FAC_A;
    double QR_A2 = (-1.0/3.0)*FAC_A;
    double EL_A = -1.0*FAC_A;
    double ER_A = -1.0*FAC_A;

    // 0 corresponds to up-type quarks, 1 corresponds to down-type quarks
    CAA_E[0] = ( QL_A1*QL_A1 + QR_A1*QR_A1 )*( EL_A*EL_A + ER_A*ER_A ); 
    CAA_O[0] = ( QL_A1*QL_A1 - QR_A1*QR_A1 )*( EL_A*EL_A - ER_A*ER_A );
    CZZ_E[0] = ( QL_Z1*QL_Z1 + QR_Z1*QR_Z1 )*( EL_Z*EL_Z + ER_Z*ER_Z );
    CZZ_O[0] = ( QL_Z1*QL_Z1 - QR_Z1*QR_Z1 )*( EL_Z*EL_Z - ER_Z*ER_Z );
    CZA_E[0] = ( QL_Z1*QL_A1 + QR_Z1*QR_A1 )*( EL_Z*EL_A + ER_Z*ER_A );
    CZA_O[0] = ( QL_Z1*QL_A1 - QR_Z1*QR_A1 )*( EL_Z*EL_A - ER_Z*ER_A );
    CAA_E[1] = ( QL_A2*QL_A2 + QR_A2*QR_A2 )*( EL_A*EL_A + ER_A*ER_A );
    CAA_O[1] = ( QL_A2*QL_A2 - QR_A2*QR_A2 )*( EL_A*EL_A - ER_A*ER_A );
    CZZ_E[1] = ( QL_Z2*QL_Z2 + QR_Z2*QR_Z2 )*( EL_Z*EL_Z + ER_Z*ER_Z );
    CZZ_O[1] = ( QL_Z2*QL_Z2 - QR_Z2*QR_Z2 )*( EL_Z*EL_Z - ER_Z*ER_Z );
    CZA_E[1] = ( QL_Z2*QL_A2 + QR_Z2*QR_A2 )*( EL_Z*EL_A + ER_Z*ER_A );
    CZA_O[1] = ( QL_Z2*QL_A2 - QR_Z2*QR_A2 )*( EL_Z*EL_A - ER_Z*ER_A );
}

Partons Process::Wp::GetPartons(int i) {
    Partons partons;
    partons.push_back(std::make_pair(2,-1));
//    partons.push_back(std::make_pair(2,-3));
//    partons.push_back(std::make_pair(2,-5));
//    partons.push_back(std::make_pair(4,-1));
    partons.push_back(std::make_pair(4,-3));
//    partons.push_back(std::make_pair(4,-5));

    return partons;
}

Process::Wm::Wm(IO::Settings &s) {
    // General Initialization for all process
    Initialize(s);
    nChannels = 2;

    // Process specific initialization
//    mz = s.GetSetting<double>("MZ");
//    mw = s.GetSetting<double>("MW");
//    double cws = mw*mw/mz/mz;
//    double sws = 1 - cws;
//    double aem = sqrt(2.0)*mw*mw*GMU*sws/M_PI;
//    double acoupl=2.0*M_PI*aem;
//    double zcoupl=M_PI*aem/sws/cws;
//    double wcoupl=sqrt(2.0)*mw*mw*GMU/2.0;
//    double sw2_eff=1-mw*mw/(mz*mz);

//    ps.SetECM(ecm);
//    ps.SetNPrimaryPart(2);
//    ps.SetIMonte(2);
//    ps.SetIQt(0);
//    std::vector<double> Mass = {mz,0,0};
//    ps.SetMass(Mass);
//    ps.SetQRange(s -> GetSetting<double>("Qmin"), s -> GetSetting<double>("Qmax"));
//    ps.SetQtRange(s -> GetSetting<double>("Qtmin"), s -> GetSetting<double>("Qtmax"));

    double gvu=2*(0.5)-4*2.0/3.0*abs(GetEW()->GetSW2());
    double gvd=2*(-0.5)-4*(-1.0/3.0)*abs(GetEW()->GetSW2());
    double gvl=2*(-0.5)-4*(-1.0)*abs(GetEW()->GetSW2());
    double gau=-1;
    double gad=1.0;
    double gal=1.0;
    gvu=gvu/2.0; 
    gvd=gvd/2.0;
    gvl=gvl/2.0;
    gau=gau/2.0;
    gad=gad/2.0;
    gal=gal/2.0;

    double FAC = sqrt(abs(GetEW()->GetZCoupl()));
    double FAC_A = sqrt(2.0*abs(GetEW()->GetACoupl()))/2.0;

    double EL_Z = (gvl-gal)*FAC/2.0;
    double ER_Z = (gvl+gal)*FAC/2.0;

    double QL_Z1 = (gvu-gau)*FAC/2.0; 
    double QR_Z1 = (gvu+gau)*FAC/2.0;
    double QL_Z2 = (gvd-gad)*FAC/2.0;
    double QR_Z2 = (gvd+gad)*FAC/2.0;

    double QL_A1 = (2.0/3.0)*FAC_A;
    double QR_A1 = (2.0/3.0)*FAC_A;
    double QL_A2 = (-1.0/3.0)*FAC_A;
    double QR_A2 = (-1.0/3.0)*FAC_A;
    double EL_A = -1.0*FAC_A;
    double ER_A = -1.0*FAC_A;

    // 0 corresponds to up-type quarks, 1 corresponds to down-type quarks
    CAA_E[0] = ( QL_A1*QL_A1 + QR_A1*QR_A1 )*( EL_A*EL_A + ER_A*ER_A ); 
    CAA_O[0] = ( QL_A1*QL_A1 - QR_A1*QR_A1 )*( EL_A*EL_A - ER_A*ER_A );
    CZZ_E[0] = ( QL_Z1*QL_Z1 + QR_Z1*QR_Z1 )*( EL_Z*EL_Z + ER_Z*ER_Z );
    CZZ_O[0] = ( QL_Z1*QL_Z1 - QR_Z1*QR_Z1 )*( EL_Z*EL_Z - ER_Z*ER_Z );
    CZA_E[0] = ( QL_Z1*QL_A1 + QR_Z1*QR_A1 )*( EL_Z*EL_A + ER_Z*ER_A );
    CZA_O[0] = ( QL_Z1*QL_A1 - QR_Z1*QR_A1 )*( EL_Z*EL_A - ER_Z*ER_A );
    CAA_E[1] = ( QL_A2*QL_A2 + QR_A2*QR_A2 )*( EL_A*EL_A + ER_A*ER_A );
    CAA_O[1] = ( QL_A2*QL_A2 - QR_A2*QR_A2 )*( EL_A*EL_A - ER_A*ER_A );
    CZZ_E[1] = ( QL_Z2*QL_Z2 + QR_Z2*QR_Z2 )*( EL_Z*EL_Z + ER_Z*ER_Z );
    CZZ_O[1] = ( QL_Z2*QL_Z2 - QR_Z2*QR_Z2 )*( EL_Z*EL_Z - ER_Z*ER_Z );
    CZA_E[1] = ( QL_Z2*QL_A2 + QR_Z2*QR_A2 )*( EL_Z*EL_A + ER_Z*ER_A );
    CZA_O[1] = ( QL_Z2*QL_A2 - QR_Z2*QR_A2 )*( EL_Z*EL_A - ER_Z*ER_A );
}

Partons Process::Wm::GetPartons(int i) {
    Partons partons;
    partons.push_back(std::make_pair(-2,1));
//    partons.push_back(std::make_pair(-2,3));
//    partons.push_back(std::make_pair(-2,5));
//    partons.push_back(std::make_pair(-4,1));
    partons.push_back(std::make_pair(-4,3));
//    partons.push_back(std::make_pair(-4,5));

    return partons;
}
