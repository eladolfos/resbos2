#include "ResBos/Process.hh"
#include "ResBos/Settings.hh"
#include "ResBos/Enums.hh"
#include "ResBos/Electroweak.hh"
#include "ResBos/QCDConst.hh"
#include "ResBos/PhaseSpace.hh"

using namespace ResBos;

void Process::Initialize(IO::Settings &s) {
    double ecm = s.GetSetting<double>("ECM");
    SetInitState();
    ew = new Electroweak(s);
    std::string beamStr = s.GetSetting<std::string>("Beam");
    if(beamStr.compare("ppb") == 0) {
        beams.first = Beam(BeamType::p,FourVector(ecm/2.0,0,0,ecm/2.0)); 
        beams.second = Beam(BeamType::pb, FourVector(ecm/2.0,0,0,-ecm/2.0));
    } else if(beamStr.compare("pp") == 0) {
        beams.first = Beam(BeamType::p,FourVector(ecm/2.0,0,0,ecm/2.0)); 
        beams.second = Beam(BeamType::p, FourVector(ecm/2.0,0,0,-ecm/2.0));
    } else if(beamStr.compare("pCu") == 0) {
        beams.first = Beam(BeamType::p,FourVector(ecm/2.0,0,0,ecm/2.0)); 
        beams.second = Beam(BeamType::Cu, FourVector(ecm/2.0,0,0,-ecm/2.0));
    } else 
        throw std::runtime_error("Invalid beam choice. Check manual for valid options.");
}

double Process::ECM() const {
    return beams.first.Energy()*beams.second.Energy();
}

DrellYan::DrellYan(IO::Settings &s) {
    // General Initialization for all process
    Initialize(s);
    nChannels = 2;
    nDim = 5;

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

    ps = new PhaseSpace(ECM()*ECM());
    std::vector<double> Mass = {GetEW()->GetMzReal(),0,0};
    ps->SetMass(Mass);
    ps->SetQRange(s.GetSetting<double>("Qmin"), s.GetSetting<double>("Qmax"));
    ps->SetQtRange(s.GetSetting<double>("Qtmin"), s.GetSetting<double>("Qtmax"));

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

double DrellYan::ME(std::vector<double> psPoint, std::vector<double> wgt) {
    // psPoint[0] = Q
    // psPoint[1] = q_T
    // psPoint[2] = y
    // psPoint[3] = theta_star
    // psPoint[4] = phi_star (Not used in resummed or asymptotic piece)
    const double EW_ALFA = 1.0/137.0359895;
    double Q_V = psPoint[0];
    double mz = GetEW() -> GetMzReal();
    double gamZ = GetEW() -> GetGamZ();
    double Propagator = pow(Q_V*Q_V-mz*mz,2)+pow(Q_V,4)*pow(gamZ/mz,2);

    double ZZ_PROP = pow(Q_V,4)/Propagator;
    double AA_PROP = 1.0;
    double ZA_PROP = Q_V*Q_V*(Q_V*Q_V-mz*mz)/Propagator;

    double ALFA_Q2 = 1.0/132.3572536;
    ZA_PROP = ZA_PROP*(ALFA_Q2/EW_ALFA);
    AA_PROP = AA_PROP*pow(ALFA_Q2/EW_ALFA,2);

    double SigS[2] = {wgt[0],wgt[2]};
    double SigA[2] = {wgt[1],wgt[3]};
    double the_sta = psPoint[3];

    double ANGFUNC_ODD[2], ANGFUNC_EVEN[2];
    ANGFUNC_EVEN[0] = (1.0 + pow(cos(the_sta),2))*(SigS[0]);
    ANGFUNC_ODD[0] = (2.0*cos(the_sta))*(SigA[0]);
    ANGFUNC_EVEN[1] = (1.0 + pow(cos(the_sta),2))*(SigS[1]);
    ANGFUNC_ODD[1] = (2.0*cos(the_sta))*(SigA[1]);

    double COEFF_EVEN[2];
    COEFF_EVEN[0] = AA_PROP*CAA_E[0] + 2.0*ZA_PROP*CZA_E[0] + ZZ_PROP*CZZ_E[0];
    COEFF_EVEN[1] = AA_PROP*CAA_E[1] + 2.0*ZA_PROP*CZA_E[1] + ZZ_PROP*CZZ_E[1];
    double COEFF_ODD[2];
    COEFF_ODD[0] = AA_PROP*CAA_O[0] + 2.0*ZA_PROP*CZA_O[0] + ZZ_PROP*CZZ_O[0];
    COEFF_ODD[1] = AA_PROP*CAA_O[1] + 2.0*ZA_PROP*CZA_O[1] + ZZ_PROP*CZZ_O[1];

    double FACTOR=2.0*(M_PI/3.0)*(4.0*2.0);

    return FACTOR*(( COEFF_EVEN[0]*ANGFUNC_EVEN[0] + COEFF_ODD[0]*ANGFUNC_ODD[0])+
            ( COEFF_EVEN[1]*ANGFUNC_EVEN[1] + COEFF_ODD[1]*ANGFUNC_ODD[1]));
}

double DrellYan::MEIntegrated(double Q_V, std::vector<double> wgt) {
    const double EW_ALFA = 1.0/137.0359895;
    double mz = GetEW() -> GetMzReal();
    double gamZ = GetEW() -> GetGamZ();
    double Propagator = pow(Q_V*Q_V-mz*mz,2)+pow(Q_V,4)*pow(gamZ/mz,2);

    double ZZ_PROP = pow(Q_V,4)/Propagator;
    double AA_PROP = 1.0;
    double ZA_PROP = Q_V*Q_V*(Q_V*Q_V-mz*mz)/Propagator;

    double ALFA_Q2 = 1.0/132.3572536;
    ZA_PROP = ZA_PROP*(ALFA_Q2/EW_ALFA);
    AA_PROP = AA_PROP*pow(ALFA_Q2/EW_ALFA,2);

    double SigS[2] = {wgt[0],wgt[2]};
    double SigA[2] = {wgt[1],wgt[3]};

    double ANGFUNC_ODD[2], ANGFUNC_EVEN[2];
    ANGFUNC_EVEN[0] = 2*M_PI*8.0/3.0*(SigS[0]);
    ANGFUNC_EVEN[1] = 2*M_PI*8.0/3.0*(SigS[1]);

    double COEFF_EVEN[2];
    COEFF_EVEN[0] = AA_PROP*CAA_E[0] + 2.0*ZA_PROP*CZA_E[0] + ZZ_PROP*CZZ_E[0];
    COEFF_EVEN[1] = AA_PROP*CAA_E[1] + 2.0*ZA_PROP*CZA_E[1] + ZZ_PROP*CZZ_E[1];
    double COEFF_ODD[2];
    COEFF_ODD[0] = AA_PROP*CAA_O[0] + 2.0*ZA_PROP*CZA_O[0] + ZZ_PROP*CZZ_O[0];
    COEFF_ODD[1] = AA_PROP*CAA_O[1] + 2.0*ZA_PROP*CZA_O[1] + ZZ_PROP*CZZ_O[1];

    double FACTOR=2.0*(M_PI/3.0)*(4.0*2.0);

    double xsec = FACTOR*(( COEFF_EVEN[0]*ANGFUNC_EVEN[0] + COEFF_ODD[0]*ANGFUNC_ODD[0])+
            ( COEFF_EVEN[1]*ANGFUNC_EVEN[1] + COEFF_ODD[1]*ANGFUNC_ODD[1]));

    if(Q_V < 60) xsec *= ALFA_Q2/(3*M_PI*Q_V*Q_V);

    return xsec;
}

void DrellYan::InitPartons() {
    partons.push_back(std::make_pair(2,-2));
    partons.push_back(std::make_pair(4,-4));
    partons.push_back(std::make_pair(1,-1));
    partons.push_back(std::make_pair(3,-3));
    partons.push_back(std::make_pair(5,-5));
}

Partons DrellYan::GetPartons(int i) const {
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

double DrellYan::H1() const { 
    return QCD::CF*(QCD::pi2/2.0-4); 
}

double DrellYan::H2(const int nf, const double Q) const {
    return QCD::CF*QCD::CA*(59*QCD::ZETA3/18.0-1535/192.0+215*QCD::pi2/216.0-pow(QCD::pi2,2)/240.0)
        + 0.25*QCD::CF*QCD::CF*(-15*QCD::ZETA3+511.0/16.0-67*QCD::pi2/12.0+17*pow(QCD::pi2,2)/45.0)
        + QCD::CF*nf/864.0*(192*QCD::ZETA3+1143-152*QCD::pi2);
}

A0::A0(IO::Settings &s) {
    // General Initialization for all process
    Initialize(s);
    nChannels = 1;
    nDim = 5;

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

    ps = new PhaseSpace(ECM()*ECM());
    std::vector<double> Mass = {0,0,0};
    ps->SetMass(Mass);
    ps->SetQRange(s.GetSetting<double>("Qmin"), s.GetSetting<double>("Qmax"));
    ps->SetQtRange(s.GetSetting<double>("Qtmin"), s.GetSetting<double>("Qtmax"));

    double FAC_A = sqrt(2.0*abs(GetEW()->GetACoupl()))/2.0;

    double QL_A1 = (2.0/3.0)*FAC_A;
    double QR_A1 = (2.0/3.0)*FAC_A;
    double QL_A2 = (-1.0/3.0)*FAC_A;
    double QR_A2 = (-1.0/3.0)*FAC_A;
    double EL_A = -1.0*FAC_A;
    double ER_A = -1.0*FAC_A;

    // 0 corresponds to up-type quarks, 1 corresponds to down-type quarks
    C_E[0] = ( QL_A1*QL_A1 + QR_A1*QR_A1 )*( EL_A*EL_A + ER_A*ER_A ); 
    C_O[0] = ( QL_A1*QL_A1 - QR_A1*QR_A1 )*( EL_A*EL_A - ER_A*ER_A );
}

double A0::ME(std::vector<double> psPoint, std::vector<double> wgt) {
    // psPoint[0] = Q
    // psPoint[1] = q_T
    // psPoint[2] = y
    // psPoint[3] = theta_star
    // psPoint[4] = phi_star (Not used in resummed or asymptotic piece)
    const double EW_ALFA = 1.0/137.0359895;
    double Q_V = psPoint[0];

    double AA_PROP = 1.0;

    double ALFA_Q2 = 1.0/132.3572536;
    AA_PROP = AA_PROP*pow(ALFA_Q2/EW_ALFA,2);

    double SigS[2] = {wgt[0],wgt[2]};
    double SigA[2] = {wgt[1],wgt[3]};
    double the_sta = psPoint[3];

    double ANGFUNC_ODD[2], ANGFUNC_EVEN[2];
    ANGFUNC_EVEN[0] = (1.0 + pow(cos(the_sta),2))*(SigS[0]);
    ANGFUNC_ODD[0] = (2.0*cos(the_sta))*(SigA[0]);
    ANGFUNC_EVEN[1] = (1.0 + pow(cos(the_sta),2))*(SigS[1]);
    ANGFUNC_ODD[1] = (2.0*cos(the_sta))*(SigA[1]);

    double COEFF_EVEN[2];
    COEFF_EVEN[0] = AA_PROP*C_E[0];
    COEFF_EVEN[1] = AA_PROP*C_E[1];
    double COEFF_ODD[2];
    COEFF_ODD[0] = AA_PROP*C_O[0];
    COEFF_ODD[1] = AA_PROP*C_O[1];

    double FACTOR=2.0*(M_PI/3.0)*(4.0*2.0);

    return FACTOR*(( COEFF_EVEN[0]*ANGFUNC_EVEN[0] + COEFF_ODD[0]*ANGFUNC_ODD[0])+
            ( COEFF_EVEN[1]*ANGFUNC_EVEN[1] + COEFF_ODD[1]*ANGFUNC_ODD[1]));
}

double A0::MEIntegrated(double Q_V, std::vector<double> wgt) {
    const double EW_ALFA = 1.0/137.0359895;
    double AA_PROP = 1.0;

    double ALFA_Q2 = 1.0/132.3572536;
    AA_PROP = AA_PROP*pow(ALFA_Q2/EW_ALFA,2);

    double SigS[2] = {wgt[0],wgt[2]};
    double SigA[2] = {wgt[1],wgt[3]};

    double ANGFUNC_ODD[2], ANGFUNC_EVEN[2];
    ANGFUNC_EVEN[0] = 2*M_PI*8.0/3.0*(SigS[0]);
    ANGFUNC_EVEN[1] = 2*M_PI*8.0/3.0*(SigS[1]);

    double COEFF_EVEN[2];
    COEFF_EVEN[0] = AA_PROP*C_E[0];
    COEFF_EVEN[1] = AA_PROP*C_E[1];
    double COEFF_ODD[2];
    COEFF_ODD[0] = AA_PROP*C_O[0];
    COEFF_ODD[1] = AA_PROP*C_O[1];

    double FACTOR=2.0*(M_PI/3.0)*(4.0*2.0);

    double xsec = FACTOR*(( COEFF_EVEN[0]*ANGFUNC_EVEN[0] + COEFF_ODD[0]*ANGFUNC_ODD[0])+
            ( COEFF_EVEN[1]*ANGFUNC_EVEN[1] + COEFF_ODD[1]*ANGFUNC_ODD[1]));

    xsec *= ALFA_Q2/(3*M_PI*Q_V*Q_V);

    return xsec;
}

void A0::InitPartons() {
    partons.push_back(std::make_pair(2,-2));
    partons.push_back(std::make_pair(4,-4));
    partons.push_back(std::make_pair(1,-1));
    partons.push_back(std::make_pair(3,-3));
    partons.push_back(std::make_pair(5,-5));
}

Partons A0::GetPartons(int i) const {
    Partons results;
    if(i==0) {
        results.push_back(partons[0]);
        results.push_back(partons[1]);
    } else if(i==1) {
        results.push_back(partons[2]);
        results.push_back(partons[3]);
        results.push_back(partons[4]);
    } else return partons;
    return results;
}

double A0::CxFCxF(double mu, double x1, double x2, int mode) {
    double total;
    for(auto parton : partons) {
        if(parton.first % 2 == 0) {

        } else {

        }
    }
}

double A0::H1() const { 
    return QCD::CF*(QCD::pi2/2.0-4); 
}

double A0::H2(const int nf, const double Q) const {
    return QCD::CF*QCD::CA*(59*QCD::ZETA3/18.0-1535/192.0+215*QCD::pi2/216.0-pow(QCD::pi2,2)/240.0)
        + 0.25*QCD::CF*QCD::CF*(-15*QCD::ZETA3+511.0/16.0-67*QCD::pi2/12.0+17*pow(QCD::pi2,2)/45.0)
        + QCD::CF*nf/864.0*(192*QCD::ZETA3+1143-152*QCD::pi2);
}
