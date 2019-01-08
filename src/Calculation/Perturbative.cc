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
                    x1Result[i] = x1Integrator.DEIntegrate(x1Low,1,1E-8,1E-6);

                    auto x2Int = std::function<double(double)>(
                            std::bind(&Perturbative::X2Integral,this,_1,S,T,U,Q,qt,i));
                    Utility::Integrate x2Integrator(x2Int);
                    x2Result[i] = x2Integrator.DEIntegrate(x2Low,1,1E-8,1E-6);
                } else {
                    x1Result[i] = x1Integrator.DEIntegrate(x1Min,1,1E-8,1E-6);
                }
            } else {
                if(doX2) {
                    auto x2Int = std::function<double(double)>(
                            std::bind(&Perturbative::X2Integral,this,_1,S,T,U,Q,qt,i));
                    Utility::Integrate x2Integrator(x2Int);
                    x2Result[i] = x2Integrator.DEIntegrate(x2Min,1,1E-8,1E-6);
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

        return resbos -> GetProcess() -> GetPert(x1,x2,sh,th,uh,GetMuR()*Q,Q,qt,mode)/T1;
    }

    double Perturbative::X2Integral(double x2, double S, double T, double U, double Q, double qt, int mode) const {
        double T2 = x2*S+T-Q*Q;
        double x1 = (-Q*Q-x2*(U-Q*Q))/T2;
        double sh = x1*x2*S;
        double th = x1*(T-Q*Q)+Q*Q;
        double uh = x2*(U-Q*Q)+Q*Q;

        return resbos -> GetProcess() -> GetPert(x1,x2,sh,th,uh,GetMuR()*Q,Q,qt,mode)/T2;
    }

    double CSMatrix(int i, int j, double Q, double qt) {
        double r = qt/Q;
        double sinCS = -r/sqrt(1+r*r);
        double cosCS = 1.0/sqrt(1+r*r);
        if(i == 0) {
            if(j == 0) 
                return 1;
            else
                return 0;
        } else if(i == 1) {
            if(j == 0) 
                return 0;
            else if(j == 1 || j == 2)
                return 1.0/(4*cosCS*cosCS);
            else
                return -1.0/(4*cosCS*cosCS);
        } else if(i == 2) {
            if(j == 0)
                return 0.5;
            else if(j == 1 || j == 2)
                return -(1+cosCS*cosCS)/(8*sinCS*sinCS*cosCS*cosCS);
            else
                return (1-3*cosCS*cosCS)/(8*sinCS*sinCS*cosCS*cosCS);
        } else if(i == 3) {
            if(j == 1)
                return 1.0/(4*sqrt(2)*sinCS*cosCS);
            else if(j == 2)
                return -1.0/(4*sqrt(2)*sinCS*cosCS);
            else
                return 0;
        }
    }

    double Perturbative::Born(double x1, double S, double T, double U, Q, qt, mode) {
        double alphas = resbos -> GetAlpi(GetMuR()*Q) * M_PI;
        double x2bar = (-Q*Q-x1*(T-Q*Q))/(x1*S+U-Q*Q);
        double B = -U/(S+T-Q*Q);
        double X1 = x1*S+U-Q*Q;
        double w1 = w1qq(x1,x2bar);
        std::vector<double> TBeta = {
            NUL(Q,t,u)*AUL(s,t,u,Q),
            NL1(Q,t,u)*AL1(s,t,u,Q),
            NL2(Q,t,u)*AL2(s,t,u,Q),
            NL12(Q,t,u)*AL12(s,t,u,Q)
        }

        std::vector<double> H(4,0);
        for(int i = 0; i < 4; ++i) {
            for(int j = 0; j < 4; ++j) {
                H[i] += CSMatrix(i,j)*TBeta[j]; // (U+L, L, T, I)
            }
        }

        
    }

}
