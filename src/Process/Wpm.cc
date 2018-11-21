#include <cmath>

#include "ResBos/Beam.hh"
#include "ResBos/Electroweak.hh"
#include "ResBos/PhaseSpace.hh"
#include "ResBos/Process/Wpm.hh"
#include "ResBos/QCDConst.hh"
#include "ResBos/ResBos.hh"
#include "ResBos/Settings.hh"

#ifdef DEBUG
#define LOGGING_LEVEL_1
#endif

#include "ResBos/Logger.hh"

namespace ResBos {

REGISTER(WPlus);
REGISTER(WMinus);

// General functions for both W+ and W-
Wpm::Wpm(ResBos *resbos_, const IO::Settings &settings) : Proces(resbos_, settings) {};

// Process specific initialization
void Wpm::Initialize(const IO::Settings &settings) {
    // Construct phase space object for the given process
    ps = new PhaseSpace(pow(resbos -> GetECM(),2));
    std::vector<double> Mass = {GetEW()->GetMwReal(),0,0};
    ps->SetMass(Mass);
    ps->SetQRange(settings.GetSettingDouble("Qmin"), settings.GetSettingDouble("Qmax"));
    ps->SetQtRange(settings.GetSettingDouble("Qtmin"), settings.GetSettingDouble("Qtmax"));

    // Define couplings using EW class
    fL2 = GetEW() -> GetWCoupl();
    coupling = M_PI*sqrt(fl2)*2.0/3.0;

    LOG_DEBUG("W Coupling: " + std::to_string(sqrt(fL2)));
}

double Wpm::ME(std::vector<double> psPoint, std::vector<double> wgt) const {
    // psPoint[0] = Q
    // psPoint[1] = q_T
    // psPoint[2] = y
    // psPoint[3] = theta_star
    // psPoint[4] = phi_star (Not used in resummed or asymptotic piece)
    double Q_V = psPoint[0];
    double mw = GetEW() -> GetMwReal();
    double gamW = GetEW() -> GetGamW();
    double Propagator = pow(Q_V*Q_V-mw*mw,2)+pow(Q_V,4)*pow(gamW/mw,2);

    double SigS = wgt[0];
    double SigA = wgt[1];
    double the_sta = psPoint[3];

    return 4.0*pow(Q_V,4)/Propagator 
        * ( fL2 * (1.0 + pow(cos(the_sta),2)) * SigS    // L0
          + sign * fL2 * (2.0*cos(the_sta)) * SigA);     // A3
}

double Wpm::H1() const { 
    return QCD::CF*(QCD::pi2/2.0-4); 
}

double Wpm::H2(const double Q) const {
    const int nf = resbos -> GetNF(Q);
    return H2(nf);
}

double Wpm::H2(const int nf) const {
    return QCD::CF*QCD::CA*(59*QCD::ZETA3/18.0-1535/192.0+215*QCD::pi2/216.0-pow(QCD::pi2,2)/240.0)
        + 0.25*QCD::CF*QCD::CF*(-15*QCD::ZETA3+511.0/16.0-67*QCD::pi2/12.0+17*pow(QCD::pi2,2)/45.0)
        + QCD::CF*nf/864.0*(192*QCD::ZETA3+1143-152*QCD::pi2);
}

WPlus::WPlus(ResBos *resbos_, const IO::Settings &settings) : Wpm(resbos_, settings) {
    name = "WPlus";
}

Partons WPlus::GetPartons(int i) const {
    Partons partons;
    partons.push_back(std::make_pair(2,-1));
    partons.push_back(std::make_pair(2,-3));
    partons.push_back(std::make_pair(2,-5));
    partons.push_back(std::make_pair(4,-1));
    partons.push_back(std::make_pair(4,-3));
    partons.push_back(std::make_pair(4,-5));
    return partons;
}

double WPlus::CxFCxF(double mu, double x1, double x2, int mode) const {
    double total1 = 0, total2 = 0;
    Partons partons = GetPartons(mode);
    for(auto parton : partons) {
        double ckm = GetEW() -> GetCKM(parton.first, parton.second);
        total1 += ckm * resbos -> GetBeams().first -> PDF(Beam::BDF::C,parton.first,x1,mu)
               * resbos -> GetBeams().second -> PDF(Beam::BDF::C,parton.second,x2,mu);
        total2 += ckm * resbos -> GetBeams().second -> PDF(Beam::BDF::C,parton.first,x2,mu)
               * resbos -> GetBeams().first -> PDF(Beam::BDF::C,parton.second,x1,mu);
    }

    if(mode % 2 == 0) return total1+total2;
    return total1 - total2;
}

WMinus::WMinus(ResBos *resbos_, const IO::Settings &settings) : Wpm(resbos_, settings) {
    name = "WMinus";
}

Partons WMinus::GetPartons(int i) const {
    Partons partons;
    partons.push_back(std::make_pair(-2,1));
    partons.push_back(std::make_pair(-2,3));
    partons.push_back(std::make_pair(-2,5));
    partons.push_back(std::make_pair(-4,1));
    partons.push_back(std::make_pair(-4,3));
    partons.push_back(std::make_pair(-4,5));
    return partons;
}

double WMinus::CxFCxF(double mu, double x1, double x2, int mode) const {
    double total1 = 0, total2 = 0;
    Partons partons = GetPartons(mode);
    for(auto parton : partons) {
        double ckm = GetEW() -> GetCKM(parton.first, parton.second);
        total1 += ckm * resbos -> GetBeams().first -> PDF(Beam::BDF::C,parton.first,x1,mu)
               * resbos -> GetBeams().second -> PDF(Beam::BDF::C,parton.second,x2,mu);
        total2 += ckm * resbos -> GetBeams().second -> PDF(Beam::BDF::C,parton.first,x2,mu)
               * resbos -> GetBeams().first -> PDF(Beam::BDF::C,parton.second,x1,mu);
    }

    if(mode % 2 == 0) return total1+total2;
    return total1 - total2;
}


