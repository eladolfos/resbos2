#include "Process.hh"
#include "Settings.hh"
#include "Enums.hh"
#include "Electroweak.hh"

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

    double gvu=2*(0.5)-4*2.0/3.0*GetEW()->GetSW2();
    double gvd=2*(-0.5)-4*(-1.0/3.0)*GetEW()->GetSW2();
    double gvl=2*(-0.5)-4*(-1.0)*GetEW()->GetSW2();
    double gau=-1;
    double gad=1.0;
    double gal=1.0;
    gvu=gvu/2.0; 
    gvd=gvd/2.0;
    gvl=gvl/2.0;
    gau=gau/2.0;
    gad=gad/2.0;
    gal=gal/2.0;

    double FAC = sqrt(GetEW()->GetZCoupl());
    double FAC_A = sqrt(2.0*GetEW()->GetACoupl())/2.0;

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
