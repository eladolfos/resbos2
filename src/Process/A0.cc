#include <cmath>

#include "ResBos/Electroweak.hh"
#include "ResBos/PhaseSpace.hh"
#include "ResBos/Process/DrellYan.hh"
#include "ResBos/QCDConst.hh"
#include "ResBos/ResBos.hh"
#include "ResBos/Settings.hh"

#ifdef DEBUG
#define LOGGING_LEVEL_1
#endif

#include "ResBos/Logger.hh"

namespace ResBos {

REGISTER(A0);

A0::A0(ResBos* resbos_, const IO::Settings &settings) : Process(resbos_,settings) {
    name = "A0";
}

// Process specific initialization
void A0::Initialize(const IO::Settings &settings) {
//    mz = settings.GetSetting<double>("MZ");
//    mw = settings.GetSetting<double>("MW");
//    double cws = mw*mw/mz/mz;
//    double sws = 1 - cws;
//    double aem = sqrt(2.0)*mw*mw*GMU*sws/M_PI;
//    double acoupl=2.0*M_PI*aem;
//    double zcoupl=M_PI*aem/sws/cws;
//    double wcoupl=sqrt(2.0)*mw*mw*GMU/2.0;
//    double sw2_eff=1-mw*mw/(mz*mz);

    ps = new PhaseSpace(pow(resbos -> GetECM(),2));
    std::vector<double> Mass = {0,0,0};
    ps->SetMass(Mass);
    ps->SetQRange(settings.GetSettingDouble("Qmin"), settings.GetSettingDouble("Qmax"));
    ps->SetQtRange(settings.GetSettingDouble("Qtmin"), settings.GetSettingDouble("Qtmax"));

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
    C_E[1] = ( QL_A2*QL_A2 + QR_A2*QR_A2 )*( EL_A*EL_A + ER_A*ER_A ); 
    C_O[1] = ( QL_A2*QL_A2 - QR_A2*QR_A2 )*( EL_A*EL_A - ER_A*ER_A );
    LOG_DEBUG("Photon Coupling to up quarks and electrons: " + std::to_string(C_E[0]) + " , " + std::to_string(C_O[0]));
    LOG_DEBUG("Photon Coupling to down quarks and electrons: " + std::to_string(C_E[1]) + " , " + std::to_string(C_O[1]));
}

double A0::ME(std::vector<double> psPoint, std::vector<double> wgt) const {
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

double A0::CxFCxF(double mu, double x1, double x2, int mode) const {
    double total;
    for(auto parton : partons) {
        if(parton.first % 2 == 0) {

        } else {

        }
    }
}

double A0::GetPhaseSpacePoint(double *x, std::vector<double>& Masses, std::vector<FourVector>& momenta) const {

}

double A0::H1() const { 
    return QCD::CF*(QCD::pi2/2.0-4); 
}

double A0::H2(const double Q) const {
    const int nf = resbos -> GetNF(Q);
    return H2(nf);
}

double A0::H2(const int nf) const {
    return QCD::CF*QCD::CA*(59.0*QCD::ZETA3/18.0-1535.0/192.0+215.0*QCD::pi2/216.0
            -pow(QCD::pi2,2)/240.0)
        + 0.25*QCD::CF*QCD::CF*(-15*QCD::ZETA3+511.0/16.0-67*QCD::pi2/12.0
                +17*pow(QCD::pi2,2)/45.0)
        + QCD::CF*nf/864.0*(192*QCD::ZETA3+1143-152*QCD::pi2);
}

}
