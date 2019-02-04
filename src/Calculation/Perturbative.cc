#include "ResBos/Perturbative.hh"
#include "ResBos/Process.hh"
#include "ResBos/QCDConst.hh"
#include "ResBos/ResBos.hh"
#include "ResBos/Settings.hh"
#include "ResBos/ThreadPool.hh"
#include "ResBos/Utility.hh"

#ifdef DEBUG
#define LOGGING_LEVEL_1
#endif

#include "ResBos/Logger.hh"

namespace ResBos {
    using namespace std::placeholders;
    using namespace QCD;
    REGISTER_CALC(Perturbative);

    // Initialize the Perturbative class;
    void Perturbative::Initialize(IO::Settings *s, ResBos *r) {
        gType = GridType::Pert;
        SetPertOrder(s -> GetSettingInt("PertOrder"));
        SetMuF(s -> GetSettingDouble("muF"));
        SetMuR(s -> GetSettingDouble("muR"));
        Calculation::Initialize(s,r);
        LOG_DEBUG("Perturbative Order: " + std::to_string(GetAsymOrder()));
    }

    // Driver function to get Perturbative piece
    std::vector<double> Perturbative::GetCalc(double Q, double qt, double y) {
        const int nAngular = resbos -> GetProcess() -> GetNAngular();
        std::vector<double> pert(resbos -> GetProcess() -> GetChannels()*nAngular,0);
        std::vector<double> x1Result(resbos -> GetProcess() -> GetChannels()*nAngular,0);
        std::vector<double> x2Result(resbos -> GetProcess() -> GetChannels()*nAngular,0);

        double ecm = resbos -> GetECM();
        double S = ecm*ecm;

        // Ensure that the rapidity is in a physically allowed region
        if(fabs(y)>GetYMax(Q,qt)) return pert;

        double MT = sqrt(qt*qt+Q*Q);
        double T = -MT*ecm*exp(-y)+Q*Q;
        double U = -MT*ecm*exp(y)+Q*Q;

        double tauP = (MT+qt)/ecm;
        double x1Low = tauP*exp(y);
        double x2Low = tauP/exp(y);

        double x1Min = -U/(S+T-Q*Q);
        double x2Min = -T/(S+U-Q*Q);

        bool doX1 = true;
        bool doX2 = true;

        if(x1Low > 1.0) doX1 = false;
        if(x2Low > 1.0) doX2 = false;

        for(int i = 0; i < pert.size(); i++) {
            if(doX1) {
                auto x1Int = std::function<double(double)>(
                        std::bind(&Perturbative::X1Integral,this,_1,S,T,U,Q,qt,i));
                Utility::Integrate x1Integrator(x1Int);

                if(doX2) {
                    x1Result[i] = x1Integrator.DEIntegrate(x1Low,1,1E-16,1E-8);

                    auto x2Int = std::function<double(double)>(
                            std::bind(&Perturbative::X2Integral,this,_1,S,T,U,Q,qt,i));
                    Utility::Integrate x2Integrator(x2Int);
                    x2Result[i] = x2Integrator.DEIntegrate(x2Low,1,1E-16,1E-8);
                } else {
                    x1Result[i] = x1Integrator.DEIntegrate(x1Min,1,1E-16,1E-8);
                }
            } else {
                if(doX2) {
                    auto x2Int = std::function<double(double)>(
                            std::bind(&Perturbative::X2Integral,this,_1,S,T,U,Q,qt,i));
                    Utility::Integrate x2Integrator(x2Int);
                    x2Result[i] = x2Integrator.DEIntegrate(x2Min,1,1E-16,1E-8);
                } else {
                    throw std::runtime_error(std::string("Error in Perturbative calculation. x1Low, x2Low = " + std::to_string(x1Low) + " " + std::to_string(x2Low)));
                }
            }
        }

        double coupl = resbos -> GetProcess() -> GetCoupling(GetMuR()*Q);
        double alpi = resbos -> GetAlpi(GetMuR()*Q);

        for(int i = 0; i < pert.size(); i++) {
            pert[i] = hbarc2*alpi*coupl*M_PI*(x1Result[i]+x2Result[i])*2*qt;
            LOG("Pert(" + std::to_string(i) + ", " + std::to_string(Q) + ", " + std::to_string(qt) 
                    + ", " + std::to_string(y) + ") = " + std::to_string(pert[i]));
        }
            
        return pert;
    }

    double Perturbative::X1Integral(double x1, double S, double T, double U, double Q, double qt, int mode) const {
        double T1 = x1*S+U-Q*Q;
        double x2 = (-Q*Q-x1*(T-Q*Q))/T1;
        double sh = x1*x2*S;
        double th = x1*(T-Q*Q)+Q*Q;
        double uh = x2*(U-Q*Q)+Q*Q;

        if(x2 < 0 || x1 < 0) return 0;

        return resbos -> GetProcess() -> GetPert(x1,x2,sh,th,uh,GetMuR()*Q,Q,qt,mode)/T1;
    }

    double Perturbative::X2Integral(double x2, double S, double T, double U, double Q, double qt, int mode) const {
        double T2 = x2*S+T-Q*Q;
        double x1 = (-Q*Q-x2*(U-Q*Q))/T2;
        double sh = x1*x2*S;
        double th = x1*(T-Q*Q)+Q*Q;
        double uh = x2*(U-Q*Q)+Q*Q;

        if(x2 < 0 || x1 < 0) return 0;

        return resbos -> GetProcess() -> GetPert(x1,x2,sh,th,uh,GetMuR()*Q,Q,qt,mode)/T2;
    }

}
