#include "process.hh"
#include "utility.hh"

#define pi M_PI
#define pi2 pi*pi
#define NC 3
#define CA NC
#define CF (NC*NC-1)/(2*NC)
#define EULER 0.577215664901
#define ZETA3 1.2020569032
#define B0 2.0*exp(-EULER)

void Process::Pert() {
    GetPoint();
    double yMax = YMaximum(q,qT);

    if(y > yMax) {
        xSect = 0;
        return;
    }
    
    if(kinCorr == 0) {
        xa = q/ECM*exp(y);
        xb = q/ECM/exp(y);
    } else if(kinCorr == 1) {
        xa = sqrt(q*q+qT*qT)/ECM*exp(y);
        xb = sqrt(q*q+qT*qT)/ECM/exp(y);
    }

    if(xa > 1 || xb > 1) {
        xSect = 0;
        return;
    }

    double amu = C4*q;
    pert = Perturb(amu);
    asym = Asympto(xa,xb,amu);
}

double Process::Perturb(double amu) {
    double expy=exp(y);
    double s = ECM*ECM;
    double tmV = sqrt(qT*qT+q*q);
    double t = -tmV*ECM/expy+q*q;
    double u = -tmV*ECM*expy+q*q;

    double rTaup=(tmV+qT)/ECM;
    double x1Low = rTaup*expy;
    double x2Low = rTaup/expy;

    double uplim = 1.0-1E-8;
    double x1Min = -u/(s+t-q*q);
    double x2Min = -t/(s+u-q*q);

    bool doX1=true, doX2=true;

    if(x1Low > 1) doX1 = false;
    if(x2Low > 1) doX2 = false;

    double x1Int = 0, x2Int = 0;

    if(doX1) {
        if(doX2) {
            auto boundX1Int = std::function<double(double)>(std::bind(&Process::X1Int,this,s,t,u,tmV,amu,std::placeholders::_1));
            Integrate x1Integral(boundX1Int);
            x1Int = x1Integral.Integral(x1Low,uplim,aerr);
            auto boundX2Int = std::function<double(double)>(std::bind(&Process::X2Int,this,s,t,u,tmV,amu,std::placeholders::_1));
            Integrate x2Integral(boundX2Int);
            x2Int = x2Integral.Integral(x2Low,uplim,aerr);
        } else {
            auto boundX1Int = std::function<double(double)>(std::bind(&Process::X1Int,this,s,t,u,tmV,amu,std::placeholders::_1));
            Integrate x1Integral(boundX1Int);
            x1Int = x1Integral.Integral(x1Low,uplim,aerr);
        }
    } else {
        if(doX2) {
            auto boundX2Int = std::function<double(double)>(std::bind(&Process::X2Int,this,s,t,u,tmV,amu,std::placeholders::_1));
            Integrate x2Integral(boundX2Int);
            x2Int = x2Integral.Integral(x2Low,uplim,aerr);
        } else {
            error(" Error in perturbative calculation!", pertError);
        }
    }

    return hbarc2*pdf->Alpi(amu)*pi*coupl*(x1Int+x2Int)*2.0*qT;
}

double Process::X1Int(double s, double t, double u, double tmV, double amu, double x1) {
    double t1 = x1*s+u-q*q;
    double x2 = (-q*q-x1*(t-q*q))/t1;
    double sh = x1*x2*s;
    double th = x1*(t-q*q)+q*q;
    double uh = x2*(u-q*q)+q*q;
    double pLumi = X1X2Int(x1,x2,sh,th,uh,amu);
    return pLumi/t1;
}

double Process::X2Int(double s, double t, double u, double tmV, double amu, double x2) {
    double t2 = x2*s+t-q*q;
    double x1 = (-q*q-x2*(u-q*q))/t2;
    double sh = x1*x2*s;
    double th = x1*(t-q*q)+q*q;
    double uh = x2*(u-q*q)+q*q;
    double pLumi = X1X2Int(x1,x2,sh,th,uh,amu);
    return pLumi/t2;
}

double Process::X1X2Int(double x1, double x2, double sh, double th, double uh, double amu) {
    double pLumi1=0, pLumi2=0;
//    if(beam == -1) {
        if(iProc != 2) {
            pLumi1 = PLumi1(x1,x2,sh,th,uh,amu);
        }
        if(iProc != 1) {
            pLumi2 = PLumi2(x1,x2,sh,th,uh,amu);
        }

        return pLumi1 + pLumi2;
//    } 
}

double ZU::PLumi1(double x1, double x2, double sh, double th, double uh, double amu) {
    double sig1 = 1.0, sig2=1.0;

    if(iPert == 1 || iPert == 3) sig1 = -1.0;

    double u_ub=0;
    double ub_u=0; 

    if(beam == -1) {
        u_ub = pdf->Apdf(2,x1,amu)*pdf->Apdf(2,x2,amu)+pdf->Apdf(4,x1,amu)*pdf->Apdf(4,x2,amu);
        ub_u = pdf->Apdf(-2,x1,amu)*pdf->Apdf(-2,x2,amu)+pdf->Apdf(-4,x1,amu)*pdf->Apdf(-4,x2,amu);
    } else if(beam == 1) {
        u_ub = pdf->Apdf(2,x1,amu)*pdf->Apdf(-2,x2,amu)+pdf->Apdf(4,x1,amu)*pdf->Apdf(-4,x2,amu);
        ub_u = pdf->Apdf(-2,x1,amu)*pdf->Apdf(2,x2,amu)+pdf->Apdf(-4,x1,amu)*pdf->Apdf(4,x2,amu);
    }

    return 1.0/sh*(u_ub*Amp2QQ(sh,th,uh)+sig1*ub_u*Amp2QQ(sh,uh,th));
}

double ZU::PLumi2(double x1, double x2, double sh, double th, double uh, double amu) {
    double sig1, sig2, sig3, sig4;
    sig1 = sig2 = sig3 = sig4 = 1.0;
    if(iPert == 1) sig2=sig4=-1.0;
    if(iPert == 3) sig1=sig4=-1.0;
    if(iPert == 4) sig1=sig2=-1.0;

    double g_qb=0, g_q=0, q_g=0, qb_g=0;

    if(beam == -1) {
        g_qb = pdf->Apdf(0,x1,amu)*(pdf->Apdf(2,x2,amu)+pdf->Apdf(4,x2,amu));
        g_q  = pdf->Apdf(0,x1,amu)*(pdf->Apdf(-2,x2,amu)+pdf->Apdf(-4,x2,amu));
        q_g  = pdf->Apdf(0,x2,amu)*(pdf->Apdf(2,x1,amu)+pdf->Apdf(4,x1,amu));
        qb_g = pdf->Apdf(0,x2,amu)*(pdf->Apdf(-2,x1,amu)+pdf->Apdf(-4,x1,amu));
    } else if(beam == 1) {
        g_qb = pdf->Apdf(0,x1,amu)*(pdf->Apdf(-2,x2,amu)+pdf->Apdf(-4,x2,amu));
        g_q  = pdf->Apdf(0,x1,amu)*(pdf->Apdf(2,x2,amu)+pdf->Apdf(4,x2,amu));
        q_g  = pdf->Apdf(0,x2,amu)*(pdf->Apdf(2,x1,amu)+pdf->Apdf(4,x1,amu));
        qb_g = pdf->Apdf(0,x2,amu)*(pdf->Apdf(-2,x1,amu)+pdf->Apdf(-4,x1,amu));
    }

    return 1.0/sh*((sig1*g_q+sig3*g_qb)*Amp2GQ(sh,th,uh)+(sig2*q_g+sig4*qb_g)*Amp2GQ(sh,uh,th));


}

double ZD::PLumi1(double x1, double x2, double sh, double th, double uh, double amu) {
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

    return 1.0/sh*(d_db*Amp2QQ(sh,th,uh)+sig1*db_d*Amp2QQ(sh,uh,th));
}

double ZD::PLumi2(double x1, double x2, double sh, double th, double uh, double amu) {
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

    return 1.0/sh*((sig1*g_q+sig3*g_qb)*Amp2GQ(sh,th,uh)+(sig2*q_g+sig4*qb_g)*Amp2GQ(sh,uh,th));


}

double Z0::PLumi1(double x1, double x2, double sh, double th, double uh, double amu) {
    double sig1 = 1.0, sig2=1.0;

    if(iPert == 1 || iPert == 3) sig1 = -1.0;

    double d_db=0;
    double db_d=0; 
    double u_ub=0;
    double ub_u=0; 

    if(beam == -1) {
        d_db = pdf->Apdf(1,x1,amu)*pdf->Apdf(1,x2,amu)+pdf->Apdf(3,x1,amu)*pdf->Apdf(3,x2,amu)+pdf->Apdf(5,x1,amu)*pdf->Apdf(5,x2,amu);
        db_d = pdf->Apdf(-1,x1,amu)*pdf->Apdf(-1,x2,amu)+pdf->Apdf(-3,x1,amu)*pdf->Apdf(-3,x2,amu)+pdf->Apdf(-5,x1,amu)*pdf->Apdf(-5,x2,amu);
        u_ub = pdf->Apdf(2,x1,amu)*pdf->Apdf(2,x2,amu)+pdf->Apdf(4,x1,amu)*pdf->Apdf(4,x2,amu);
        ub_u = pdf->Apdf(-2,x1,amu)*pdf->Apdf(-2,x2,amu)+pdf->Apdf(-4,x1,amu)*pdf->Apdf(-4,x2,amu);
    } else if(beam == 1) {
        d_db = pdf->Apdf(1,x1,amu)*pdf->Apdf(-1,x2,amu)+pdf->Apdf(3,x1,amu)*pdf->Apdf(-3,x2,amu)+pdf->Apdf(5,x1,amu)*pdf->Apdf(-5,x2,amu);
        db_d = pdf->Apdf(-1,x1,amu)*pdf->Apdf(1,x2,amu)+pdf->Apdf(-3,x1,amu)*pdf->Apdf(3,x2,amu)+pdf->Apdf(-5,x1,amu)*pdf->Apdf(5,x2,amu);
        u_ub = pdf->Apdf(2,x1,amu)*pdf->Apdf(-2,x2,amu)+pdf->Apdf(4,x1,amu)*pdf->Apdf(-4,x2,amu);
        ub_u = pdf->Apdf(-2,x1,amu)*pdf->Apdf(2,x2,amu)+pdf->Apdf(-4,x1,amu)*pdf->Apdf(4,x2,amu);
    }

    u_ub *= zeff[0];
    d_db *= zeff[1];
    ub_u *= zeff[0];
    db_d *= zeff[1];

    return 1.0/sh*((u_ub+d_db)*Amp2QQ(sh,th,uh)+sig1*(ub_u+db_d)*Amp2QQ(sh,uh,th));
}

double Z0::PLumi2(double x1, double x2, double sh, double th, double uh, double amu) {
    double sig1, sig2, sig3, sig4;
    sig1 = sig2 = sig3 = sig4 = 1.0;
    if(iPert == 1) sig2=sig4=-1.0;
    if(iPert == 3) sig1=sig4=-1.0;
    if(iPert == 4) sig1=sig2=-1.0;

    double g_qb=0, g_q=0, q_g=0, qb_g=0;

    if(beam == -1) {
        g_qb = zeff[1]*pdf->Apdf(0,x1,amu)*(pdf->Apdf(1,x2,amu)+pdf->Apdf(3,x2,amu)+pdf->Apdf(5,x2,amu));
        g_q  = zeff[1]*pdf->Apdf(0,x1,amu)*(pdf->Apdf(-1,x2,amu)+pdf->Apdf(-3,x2,amu)+pdf->Apdf(-5,x2,amu));
        q_g  = zeff[1]*pdf->Apdf(0,x2,amu)*(pdf->Apdf(1,x1,amu)+pdf->Apdf(3,x1,amu)+pdf->Apdf(5,x2,amu));
        qb_g = zeff[1]*pdf->Apdf(0,x2,amu)*(pdf->Apdf(-1,x1,amu)+pdf->Apdf(-3,x1,amu)+pdf->Apdf(-5,x2,amu));
        g_qb += zeff[0]*pdf->Apdf(0,x1,amu)*(pdf->Apdf(2,x2,amu)+pdf->Apdf(4,x2,amu));
        g_q  += zeff[0]*pdf->Apdf(0,x1,amu)*(pdf->Apdf(-2,x2,amu)+pdf->Apdf(-4,x2,amu));
        q_g  += zeff[0]*pdf->Apdf(0,x2,amu)*(pdf->Apdf(2,x1,amu)+pdf->Apdf(4,x1,amu));
        qb_g += zeff[0]*pdf->Apdf(0,x2,amu)*(pdf->Apdf(-2,x1,amu)+pdf->Apdf(-4,x1,amu));
    } else if(beam == 1) {
        g_qb = zeff[1]*pdf->Apdf(0,x1,amu)*(pdf->Apdf(-1,x2,amu)+pdf->Apdf(-3,x2,amu)+pdf->Apdf(-5,x2,amu));
        g_q  = zeff[1]*pdf->Apdf(0,x1,amu)*(pdf->Apdf(1,x2,amu)+pdf->Apdf(3,x2,amu)+pdf->Apdf(5,x2,amu));
        q_g  = zeff[1]*pdf->Apdf(0,x2,amu)*(pdf->Apdf(1,x1,amu)+pdf->Apdf(3,x1,amu)+pdf->Apdf(5,x2,amu));
        qb_g = zeff[1]*pdf->Apdf(0,x2,amu)*(pdf->Apdf(-1,x1,amu)+pdf->Apdf(-3,x1,amu)+pdf->Apdf(-5,x2,amu));
        g_qb += zeff[0]*pdf->Apdf(0,x1,amu)*(pdf->Apdf(-2,x2,amu)+pdf->Apdf(-4,x2,amu));
        g_q  += zeff[0]*pdf->Apdf(0,x1,amu)*(pdf->Apdf(2,x2,amu)+pdf->Apdf(4,x2,amu));
        q_g  += zeff[0]*pdf->Apdf(0,x2,amu)*(pdf->Apdf(2,x1,amu)+pdf->Apdf(4,x1,amu));
        qb_g += zeff[0]*pdf->Apdf(0,x2,amu)*(pdf->Apdf(-2,x1,amu)+pdf->Apdf(-4,x1,amu));
    }

    return 1.0/sh*((sig1*g_q+sig3*g_qb)*Amp2GQ(sh,th,uh)+(sig2*q_g+sig4*qb_g)*Amp2GQ(sh,uh,th));


}

double Process::Amp2QQ(double sh, double th, double uh) {
    double amp = (pow(sh+uh,2)+pow(th+sh,2))/uh/th;
    double mT = sqrt(q*q+qT*qT);
    double fact = 1.0;

    if(iPert == 1) fact = qT*q/pow(mT,2)*Rm(uh,th)/Rp(th,uh);
    else if(iPert == 2) fact = qT*qT/pow(mT,2);
    else if(iPert == 3) fact = q/mT;
    else if(iPert == 4) fact = 2*qT/mT*Rm(uh,th)/Rp(th,uh);

    return fact*amp*2.0/3.0/pi;
}

double Process::Amp2GQ(double sh, double th, double uh) {
    double amp = -(pow(sh+th,2)+pow(th+uh,2))/sh/uh;

    double mT = sqrt(q*q+qT*qT);
    double fact = 1.0;

    if(iPert == 1) fact = qT*q/pow(mT,2)*(2.0*pow(sh+th,2)-pow(sh+uh,2))/Rp(th,uh);
    else if(iPert == 2) fact = qT*qT/pow(mT,2)*Rp(-sh,uh)/Rp(sh,uh);
    else if(iPert == 3) fact = q/mT*(1-2*uh*(q*q-sh)/Rp(sh,uh));
    else if(iPert == 4) fact = 2*qT/mT*(1+(2*sh*(q*q-sh))/Rp(sh,uh));

    return fact*amp/4.0/pi;
}
