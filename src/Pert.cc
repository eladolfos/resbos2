#include "Process.hh"
#include "Utility.hh"

// Driver function for calculating the Perturbative piece, currently only works for DY like processes
std::vector<double> Process::Pert(std::vector<double> Point) {
    double Q = Point[0];
    double Qt = Point[1];
    double y = Point[2];
    double yMax = YMaximum(Q,Qt);
    std::vector<double> x1Int(nModesPert), x2Int(nModesPert), total(nModesPert);
    std::fill(total.begin(),total.end(),0);

    if(std::abs(y) > yMax) {
        return total;
    }

    double amu = C4*Q;

    double expy=exp(y);
    double s = ECM*ECM;
    double tmV = sqrt(Qt*Qt+Q*Q);
    double t = -tmV*ECM/expy+Q*Q;
    double u = -tmV*ECM*expy+Q*Q;

    double rTaup=(tmV+Qt)/ECM;
    double x1Low = rTaup*expy;
    double x2Low = rTaup/expy;

    double uplim = 1.0-1E-8;
    double x1Min = -u/(s+t-Q*Q);
    double x2Min = -t/(s+u-Q*Q);

    bool doX1=true, doX2=true;

    if(x1Low > 1) doX1 = false;
    if(x2Low > 1) doX2 = false;

    for(int i = 0; i < nModesPert; i++) {
        if(doX1) {
            if(doX2) {
                auto boundX1Int = std::function<double(double)>(std::bind(&Process::X1Int,this,s,t,u,tmV,amu,std::placeholders::_1,Q,Qt,i));
                Integrate x1Integral(boundX1Int);
                x1Int[i] = x1Integral.Adzint(x1Low, uplim,1E-16,1E-4,2,2);
                auto boundX2Int = std::function<double(double)>(std::bind(&Process::X2Int,this,s,t,u,tmV,amu,std::placeholders::_1,Q,Qt,i));
                Integrate x2Integral(boundX2Int);
                x2Int[i] = x2Integral.Adzint(x2Low, uplim,1E-16,1E-4,2,2);
            } else {
                auto boundX1Int = std::function<double(double)>(std::bind(&Process::X1Int,this,s,t,u,tmV,amu,std::placeholders::_1,Q,Qt,i));
                Integrate x1Integral(boundX1Int);
                x1Int[i] = x1Integral.Adzint(x1Min, uplim,1E-16,1E-4,2,2);
            }
        } else {
            if(doX2) {
                auto boundX2Int = std::function<double(double)>(std::bind(&Process::X2Int,this,s,t,u,tmV,amu,std::placeholders::_1,Q,Qt,i));
                Integrate x2Integral(boundX2Int);
                x2Int[i] = x2Integral.Adzint(x2Min, uplim,1E-16,1E-4,2,2);
            } else {
                throw std::runtime_error("Error in perturbative calculation!");
            }
        }
        SetCoupling(Q);
        total[i] = hbarc2*pdf->Alpi(amu)*M_PI*(x1Int[i]+x2Int[i])*2.0*Qt*coupl;
    }

    return total;
}

// Integral over x1
double Process::X1Int(double s, double t, double u, double tmV, double amu, double x1, double Q, double Qt, int mode) {
    double t1 = x1*s+u-Q*Q;
    double x2 = (-Q*Q-x1*(t-Q*Q))/t1;
    double sh = x1*x2*s;
    double th = x1*(t-Q*Q)+Q*Q;
    double uh = x2*(u-Q*Q)+Q*Q;
    std::vector<double> pLumi = X1X2Int(x1,x2,sh,th,uh,amu,Q,Qt);
    return pLumi[mode]/t1;
}

// Integral over x2
double Process::X2Int(double s, double t, double u, double tmV, double amu, double x2, double Q, double Qt, int mode) {
    double t2 = x2*s+t-Q*Q;
    double x1 = (-Q*Q-x2*(u-Q*Q))/t2;
    double sh = x1*x2*s;
    double th = x1*(t-Q*Q)+Q*Q;
    double uh = x2*(u-Q*Q)+Q*Q;
    std::vector<double> pLumi = X1X2Int(x1,x2,sh,th,uh,amu,Q,Qt);
    return pLumi[mode]/t2;
}

// Integral over x1 and x2
std::vector<double> Process::X1X2Int(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {
    std::vector<double> pLumi1(nModesPert), pLumi2(nModesPert), total(nModesPert);
    if(iProc != 2) {
        pLumi1 = PLumi1(x1,x2,sh,th,uh,amu,Q,Qt);
    }
    if(iProc != 1) {
        pLumi2 = PLumi2(x1,x2,sh,th,uh,amu,Q,Qt);
    }

    for(int i = 0; i < nModesPert; i++) {
        total[i] = pLumi1[i] + pLumi2[i];
    }

    return total;
}

// Calculates the amplitude for QQ initial state
std::vector<double> Process::Amp2QQ(double sh, double th, double uh, double Q, double Qt) {
    std::vector<double> amp2(5);
    double amp = (pow(sh+uh,2)+pow(th+sh,2))/uh/th;
    double mT = sqrt(Q*Q+Qt*Qt);

    amp2[0] = amp*2.0/3.0/M_PI;
    amp2[1] = amp2[0]*Qt*Q/pow(mT,2)*Rm(Q,uh,th)/Rp(Q,th,uh);
    amp2[2] = amp2[0]*Qt*Qt/pow(mT,2);
    amp2[3] = amp2[0]*Q/mT;
    amp2[4] = amp2[0]*2*Qt/mT*Rm(Q,uh,th)/Rp(Q,th,uh);

    return amp2;
}

// Calculates the amplitude for GQ initial state
std::vector<double> Process::Amp2GQ(double sh, double th, double uh, double Q, double Qt) {
    std::vector<double> amp2(5);
    double amp = -(pow(sh+th,2)+pow(th+uh,2))/sh/uh;

    double mT = sqrt(Q*Q+Qt*Qt);

    amp2[0] = amp/4.0/M_PI;
    amp2[1] = amp2[0]*Qt*Q/pow(mT,2)*(2.0*pow(sh+th,2)-pow(sh+uh,2))/Rp(Q,sh,uh);
    amp2[2] = amp2[0]*Qt*Qt/pow(mT,2)*Rp(Q,-sh,uh)/Rp(Q,sh,uh);
    amp2[3] = amp2[0]*Q/mT*(1-2*uh*(Q*Q-sh)/Rp(Q,sh,uh));
    amp2[4] = amp2[0]*2*Qt/mT*(1+(2*sh*(Q*Q-sh))/Rp(Q,sh,uh)); 

    return amp2;
}
