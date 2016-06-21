#include "Process.hh"
#include "Utility.hh"

double Process::Pert(double Q, double Qt, double y) {
    double yMax = YMaximum(Q,Qt);

    if(y > yMax) {
        return 0;
    }
   
    C4 = 1;
    double amu = C4*Q;
    return Perturb(Q,Qt,y,amu);
}

double Process::Perturb(double Q, double Qt, double y, double amu) {
    double ECM = 8000;
    double expy=exp(y);
    double s = ECM*ECM;
    double tmV = sqrt(Qt*Qt+Q*Q);
    double t = -tmV*ECM/expy+Q*Q;
    double u = -tmV*ECM*expy+Q*Q;

    double rTaup=(tmV+Qt)/ECM;
    double x1Low = rTaup*expy;
    double x2Low = rTaup/expy;

    double uplim = 1.0;
    double x1Min = -u/(s+t-Q*Q);
    double x2Min = -t/(s+u-Q*Q);

    bool doX1=true, doX2=true;

    if(x1Low > 1) doX1 = false;
    if(x2Low > 1) doX2 = false;

    double x1Int = 0, x2Int = 0;

    if(doX1) {
        if(doX2) {
            auto boundX1Int = std::function<double(double)>(std::bind(&Process::X1Int,this,s,t,u,tmV,amu,std::placeholders::_1,Q,Qt));
            Integrate x1Integral(boundX1Int);
            x1Int = x1Integral.Adzint(x1Low, uplim,1E-16,1E-4,2,2);
            auto boundX2Int = std::function<double(double)>(std::bind(&Process::X2Int,this,s,t,u,tmV,amu,std::placeholders::_1,Q,Qt));
            Integrate x2Integral(boundX2Int);
            x2Int = x2Integral.Adzint(x2Low, uplim,1E-16,1E-4,2,2);
        } else {
            auto boundX1Int = std::function<double(double)>(std::bind(&Process::X1Int,this,s,t,u,tmV,amu,std::placeholders::_1,Q,Qt));
            Integrate x1Integral(boundX1Int);
            x1Int = x1Integral.Adzint(x1Low, uplim,1E-16,1E-4,2,2);
        }
    } else {
        if(doX2) {
            auto boundX2Int = std::function<double(double)>(std::bind(&Process::X2Int,this,s,t,u,tmV,amu,std::placeholders::_1,Q,Qt));
            Integrate x2Integral(boundX2Int);
            x2Int = x2Integral.Adzint(x2Low, uplim,1E-16,1E-4,2,2);
        } else {
            throw std::runtime_error("Error in perturbative calculation!");
        }
    }

    return hbarc2*pdf->Alpi(amu)*M_PI*coupl*(x1Int+x2Int)*2.0*Qt;
}

double Process::X1Int(double s, double t, double u, double tmV, double amu, double x1, double Q, double Qt) {
    double t1 = x1*s+u-Q*Q;
    double x2 = (-Q*Q-x1*(t-Q*Q))/t1;
    double sh = x1*x2*s;
    double th = x1*(t-Q*Q)+Q*Q;
    double uh = x2*(u-Q*Q)+Q*Q;
    double pLumi = X1X2Int(x1,x2,sh,th,uh,amu,Q,Qt);
    return pLumi/t1;
}

double Process::X2Int(double s, double t, double u, double tmV, double amu, double x2, double Q, double Qt) {
    double t2 = x2*s+t-Q*Q;
    double x1 = (-Q*Q-x2*(u-Q*Q))/t2;
    double sh = x1*x2*s;
    double th = x1*(t-Q*Q)+Q*Q;
    double uh = x2*(u-Q*Q)+Q*Q;
    double pLumi = X1X2Int(x1,x2,sh,th,uh,amu,Q,Qt);
    return pLumi/t2;
}

double Process::X1X2Int(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {
    double pLumi1=0, pLumi2=0;
    beam = 1;
//    if(beam == -1) {
        if(iProc != 2) {
            pLumi1 = PLumi1(x1,x2,sh,th,uh,amu,Q,Qt);
        }
        if(iProc != 1) {
            pLumi2 = PLumi2(x1,x2,sh,th,uh,amu,Q,Qt);
        }

        return pLumi1 + pLumi2;
//    } 
}

double DY::PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {
    double sig1 = 1.0, sig2=1.0;

    if(iPert == 1 || iPert == 3) sig1 = -1.0;

    double d_db=0;
    double db_d=0; 

    if(beam == -1) {
        d_db = pdf->Apdf(1,x1,amu)*pdf->Apdf(1,x2,amu)+pdf->Apdf(3,x1,amu)*pdf->Apdf(3,x2,amu)+pdf->Apdf(5,x1,amu)*pdf->Apdf(5,x2,amu);
        db_d = pdf->Apdf(-1,x1,amu)*pdf->Apdf(-1,x2,amu)+pdf->Apdf(-3,x1,amu)*pdf->Apdf(-3,x2,amu)+pdf->Apdf(-5,x1,amu)*pdf->Apdf(-5,x2,amu);
    } else if(beam == 1) {
        d_db = pdf->Apdf(1,x1,amu)*pdf->Apdf(-1,x2,amu)+pdf->Apdf(3,x1,amu)*pdf->Apdf(-3,x2,amu)+pdf->Apdf(5,x1,amu)*pdf->Apdf(-5,x2,amu);
        db_d = pdf->Apdf(-1,x1,amu)*pdf->Apdf(1,x2,amu)+pdf->Apdf(-3,x1,amu)*pdf->Apdf(3,x2,amu)+pdf->Apdf(-5,x1,amu)*pdf->Apdf(5,x2,amu);
    }

    return 1.0/sh*(d_db*Amp2QQ(sh,th,uh,Q,Qt)+sig1*db_d*Amp2QQ(sh,uh,th,Q,Qt));
}

double DY::PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {
    double sig1, sig2, sig3, sig4;
    sig1 = sig2 = sig3 = sig4 = 1.0;
    if(iPert == 1) sig2=sig4=-1.0;
    if(iPert == 3) sig1=sig4=-1.0;
    if(iPert == 4) sig1=sig2=-1.0;

    double g_qb=0, g_q=0, q_g=0, qb_g=0;

    if(beam == -1) {
        g_qb = pdf->Apdf(0,x1,amu)*(pdf->Apdf(1,x2,amu)+pdf->Apdf(3,x2,amu)+pdf->Apdf(5,x2,amu));
        g_q  = pdf->Apdf(0,x1,amu)*(pdf->Apdf(-1,x2,amu)+pdf->Apdf(-3,x2,amu)+pdf->Apdf(-5,x2,amu));
        q_g  = pdf->Apdf(0,x2,amu)*(pdf->Apdf(1,x1,amu)+pdf->Apdf(3,x1,amu)+pdf->Apdf(5,x2,amu));
        qb_g = pdf->Apdf(0,x2,amu)*(pdf->Apdf(-1,x1,amu)+pdf->Apdf(-3,x1,amu)+pdf->Apdf(-5,x2,amu));
    } else if(beam == 1) {
        g_qb = pdf->Apdf(0,x1,amu)*(pdf->Apdf(-1,x2,amu)+pdf->Apdf(-3,x2,amu)+pdf->Apdf(-5,x2,amu));
        g_q  = pdf->Apdf(0,x1,amu)*(pdf->Apdf(1,x2,amu)+pdf->Apdf(3,x2,amu)+pdf->Apdf(5,x2,amu));
        q_g  = pdf->Apdf(0,x2,amu)*(pdf->Apdf(1,x1,amu)+pdf->Apdf(3,x1,amu)+pdf->Apdf(5,x2,amu));
        qb_g = pdf->Apdf(0,x2,amu)*(pdf->Apdf(-1,x1,amu)+pdf->Apdf(-3,x1,amu)+pdf->Apdf(-5,x2,amu));
    }

    return 1.0/sh*((sig1*g_q+sig3*g_qb)*Amp2GQ(sh,th,uh,Q,Qt)+(sig2*q_g+sig4*qb_g)*Amp2GQ(sh,uh,th,Q,Qt));


}

double Process::Amp2QQ(double sh, double th, double uh, double Q, double Qt) {
    double amp = (pow(sh+uh,2)+pow(th+sh,2))/uh/th;
    double mT = sqrt(Q*Q+Qt*Qt);
    double fact = 1.0;

    if(iPert == 1) fact = Qt*Q/pow(mT,2)*Rm(uh,th)/Rp(th,uh);
    else if(iPert == 2) fact = Qt*Qt/pow(mT,2);
    else if(iPert == 3) fact = Q/mT;
    else if(iPert == 4) fact = 2*Qt/mT*Rm(uh,th)/Rp(th,uh);

    return fact*amp*2.0/3.0/M_PI;
}

double Process::Amp2GQ(double sh, double th, double uh, double Q, double Qt) {
    double amp = -(pow(sh+th,2)+pow(th+uh,2))/sh/uh;

    double mT = sqrt(Q*Q+Qt*Qt);
    double fact = 1.0;

    if(iPert == 1) fact = Qt*Q/pow(mT,2)*(2.0*pow(sh+th,2)-pow(sh+uh,2))/Rp(th,uh);
    else if(iPert == 2) fact = Qt*Qt/pow(mT,2)*Rp(-sh,uh)/Rp(sh,uh);
    else if(iPert == 3) fact = Q/mT*(1-2*uh*(Q*Q-sh)/Rp(sh,uh));
    else if(iPert == 4) fact = 2*Qt/mT*(1+(2*sh*(Q*Q-sh))/Rp(sh,uh));

    return fact*amp/4.0/M_PI;
}
