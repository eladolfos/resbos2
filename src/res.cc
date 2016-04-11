#include "process.hh"
#include "utility.hh"

#include <time.h>

#define pi M_PI
#define pi2 pi*pi
#define NC 3
#define CA NC
#define CF (NC*NC-1)/(2*NC)
#define EULER 0.577215664901
#define ZETA3 1.2020569032
#define B0 2.0*exp(-EULER)

double zeroJ0[23]={1E-5,2.4048256,5.5200781,8.6537279,11.7915344,14.9309177,18.0710640,
    21.2116366,24.3524715,27.4934791,30.6346065,33.7758202,36.9170984,40.0584258,
    43.1997917,46.3411884,49.4826099,52.6240518,55.7655108,58.9069839,62.0484692,
    65.1899648,68.3314693};

void Process::Resum() {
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

    double resTot = 0;
    int last = 0;
    for(int i=0; i < 22; i++){
        double dnLim = zeroJ0[i];
        double upLim = zeroJ0[i+1];
        clock_t t;
        t=clock();
//        auto boundZjsudnpt = std::function<double(double)>(std::bind(&Process::Zjsudnpt,this,std::placeholders::_1));
        auto boundZjsudnpt = [this](double b){ return Zjsudnpt(b); };
        Integrate zjsudnptInt(boundZjsudnpt);
        double res = zjsudnptInt.Integral(dnLim, upLim,aerr);
        t = clock() - t;
        resTot += res;
        if(fabs(res/resTot) > serr && i > 0) break;
        last = i;
    }

    double bE = zeroJ0[last]/qT;
    double res2 = ResumAsy(bE);

    resTot /= (2*qT*qT);
    resTot += res2;

    xSect = coupl*hbarc2*resTot/ECM/ECM*2*qT;
}

double Process::Zjsudnpt(double z) {
    double sB = z/qT;
    double nonPert = NonPert(sB);
    if(iNptCut == 1) return 0;

    if(kinCorr == 0) {
        double sud = Sudakov(sB);
        double cfcf = CxfCxf(sB);

        return z*BesJ0(z)*sud*cfcf*nonPert;
    } else {
        if(qHold != q || qTHold != qT || yHold != y || iReset != 0) {
            qHold = q;
            qTHold = qT;
            yHold = y;
            iFrstrn = 1;
            iReset = 0;
        }
        if(iFrstrn == 1) {
            bDep.clear();
            bDep.resize(nbLoop);
            bDepFac.clear();
            bDepFac.resize(nbLoop);

    
            double bHigh = 1;
            double bLow = 0;
            double deltaB = (bHigh - bLow)/((double)nbLoop);
            double arvar = -deltaB/2.0;
            for(int i = 0; i < nbLoop; i++){
                arvar += deltaB;
                double sBIn = tan(pi*arvar/2.0)/nbGrid;
                bDep[i]=arvar;
                double sud = Sudakov(sBIn);
                double cfcf = CxfCxf(sBIn);
                bDepFac[i] = sud*cfcf;
            }

            iFrstrn = -999;
        }
        double rarvar = atan(nbGrid*sB)/(pi/2.0);
        int index = (int)(rarvar*nbLoop);
        int npoly = polyo+1-int((double)(polyo+1)/2.0);
        if(index+npoly > nbLoop) {
            index = nbLoop - npoly;
        } else if(index < npoly) {
            index = npoly;
        }
        for(int i = 0; i < npoly; i++){
            divary[i] = bDepFac[index-i];
            divary[npoly+i] = bDepFac[index+i-1];
            divvec[i] = bDep[index-i];
            divvec[npoly+i] = bDep[index+i-1];
        }
        int dipoly = 2*npoly;

        return z*BesJ0(z)*nonPert*DivDif(divary,divvec,dipoly,rarvar,polyo);
    }
}

double Process::NonPert(double b){
    double b2 = b*b;
    double exponent;
    double bStar=b/(sqrt(1+pow(b/bMax,2)));
    double x_0 = 0.01;
    double lambda=0.2;
    switch(iNonPert){
        case 1:
            exponent=b2*(g[0]+g[1]*log(q/2.0/Q0));
            break;
        case 2:
            exponent=g[1]*4.0*AVec[0]*log(C2*q*bMax/C1)*log(b/bStar);
            break;
        case 3:
            exponent=b*(g[0]*(b+g[2]*log(100*xa*xb)+g[1]*b*log(q/2.0/Q0)));
            break;
        case 4:
            exponent=b2*(g[0]+g[2]*log(100*xa*xb)+g[1]*log(q/2.0/Q0));
            break;
        case 5:
            exponent=b2*(g[0]*(1+g[2]*log(100*xa*xb))+g[1]*log(q/2.0/Q0));
            break;
        case 6:
            exponent=g[0]*b2+g[1]*log(b/bStar)*log(q/Q0)+g[2]*b2*(pow(x_0/xa,lambda)+pow(x_0/xb,lambda));
            break;
        case 7:
            exponent=b2*g[0];
            break;
    }

    if(exponent>nptCut) {
        iNptCut = 1;
        return 0;
    }
    
    iNptCut = 0;
    return exp(-exponent);
}

double Process::Sudakov(double b) {
    double bStar=b/(sqrt(1+pow(b/bMax,2)));

    double upLim = 2*log(C2*q);
    double dnLim = 2*log(C1/bStar);
    
    auto boundSudInt = std::function<double(double)>(std::bind(&Process::SudInt,this,std::placeholders::_1));
    Integrate sudInt(boundSudInt);
    if(upLim > dnLim) {
        return exp(-sudInt.Integral(dnLim, upLim,aerr));
    } else {
        return exp(sudInt.Integral(upLim, dnLim,aerr));
    }
}

double Process::SudInt(double dlmu2){
    double amu = sqrt(exp(dlmu2));
    double sAlpi = pdf -> Alpi(amu);
    int nfEff = pdf -> NFL(amu);

    ABSetup(nfEff);
    nf = nfEff;

    double sQ = C2*q;
    double sudInt = 0;
    double dlQ = log(sQ*sQ)-dlmu2;
    for(int i=0; i<AVec.size(); i++){
        sudInt += pow(sAlpi,i+1)*dlQ*AVec[i];
    }
    for(int i=0; i<BVec.size(); i++){
        sudInt += pow(sAlpi,i+1)*BVec[i];
    }

    return sudInt;
}

double Process::ResumAsy(double b) {
    double dbe=1.0/(b*qT*qT);
    double fic0 = FIC(b);
    double fic1 = (FIC(b+dbe/2.0)-FIC(b-dbe/2.0))/dbe;
    double fic2 = (FIC(b+dbe/2.0)-2.0*FIC(b)+FIC(b-dbe))/dbe/dbe;
    double fis0 = FIS(b);
    double fis1 = (FIS(b+dbe/2.0)-FIS(b-dbe/2.0))/dbe;
    double fis2 = (FIS(b+dbe/2.0)-2.0*FIS(b)+FIS(b-dbe))/dbe/dbe;
    double t1 = b*qT-pi/4.0;
    double t2 = cos(t1);
    double t3 = sin(t1);
    double t4 = 1.0/qT;
    double yic = t2*(-t4*t4*fic1)+t3*(-t4*fic0+t4*t4*t4*fic2);
    double yis = t3*(-t4*t4*fis1)+t2*(t4*fis0-t4*t4*t4*fis2);

    return 0.5*(yic-yis);
}

std::vector<double> Process::FICIS(double b) {
    double nonPert = NonPert(b);
    std::vector<double> results;
    results.resize(3);
    if(iNptCut == 1) {
        return results;
    }
    results[0] = 1.0/(b*qT);
    results[1] = sqrt(2*b/pi/qT);
    results[2] = nonPert*Sudakov(b)*CxfCxf(b);
    return results;
}

#define p00 1
#define p02 -1.0*9.0/2.0/(8.0*8.0)
#define p04 1.0*9.0*25.0*49.0/24.0/(8.0*8.0*8.0*8.0)
#define q01 -1.0/8.0
#define q03 1.0*9.0*25.0/6.0/(8.0*8.0*8.0)

double Process::FIC(double b) {
    std::vector<double> results = FICIS(b);
    double t3=p00+p02*results[0]*results[0]+p04*pow(results[0],4);
    return results[1]*t3*results[2];
}

double Process::FIS(double b) {
    std::vector<double> results = FICIS(b);
    double t3=q01*results[0]+q03*pow(results[0],3);
    return results[1]*t3*results[2];
}

double Process::CxfCxf(double b) {
    if(iFast == 1) return FastCxfCxf(b);
    else if(iFast == 2) return GridCxfCxf(b);
    else return FullCxfCxf(b);
}

double ZU::FullCxfCxf(double b) {
    double bStar = b/(sqrt(1+pow(b/bMax,2)));
    double amu = C3/bStar;
    double u_ub, ub_u;
    if(amu > ECM) return 0;
    double cnvxa[4], cnvxb[4];
    for(int i = 0; i < 2; i++) {
        cnvxa[i]=Conv(2*(i+1),xa,amu);
        cnvxb[i]=Conv(2*(i+1),xb,amu);
        if(i == 0) {
            cnvxa[2+i]=Conv(-2*(i+1),xa,amu);
            cnvxb[2+i]=Conv(-2*(i+1),xb,amu);
        } else {
            cnvxa[2+i]=cnvxa[i];
            cnvxb[2+i]=cnvxb[i];
        }
    }
    if(beam == -1) {
        u_ub = cnvxa[0]*cnvxb[0] + cnvxa[1]*cnvxb[1];
        ub_u = cnvxa[2]*cnvxb[2] + cnvxa[3]*cnvxb[3];
    } else if(beam == 1) {
        u_ub = cnvxa[0]*cnvxb[2] + cnvxa[1]*cnvxb[3];
        ub_u = cnvxa[2]*cnvxb[0] + cnvxa[3]*cnvxb[1];
    } else if(beam == 0) {
        double u_ub_p = cnvxa[0]*cnvxb[2] + cnvxa[1]*cnvxb[3];
        double ub_u_p = cnvxa[2]*cnvxb[0] + cnvxa[3]*cnvxb[1];
        cnvxb[0] = Conv(1,xb,amu); 
        cnvxb[2] = Conv(-1,xb,amu);
        double u_ub_n = cnvxa[0]*cnvxb[2] + cnvxa[1]*cnvxb[3];
        double ub_u_n = cnvxa[2]*cnvxb[0] + cnvxa[3]*cnvxb[1];

        u_ub = (1-fractN)*u_ub_p + fractN*u_ub_n;
        ub_u = (1-fractN)*ub_u_p + fractN*ub_u_n;
    }

    if(lepasy == 1) return u_ub - ub_u;
    else return u_ub + ub_u;
}

double ZD::FullCxfCxf(double b) {
    double bStar = b/(sqrt(1+pow(b/bMax,2)));
    double amu = C3/bStar;
    double d_db, db_d;
    if(amu > ECM) return 0;
    double cnvxa[6], cnvxb[6];
    for(int i = 0; i < 3; i++) {
        cnvxa[i]=Conv(2*i+1,xa,amu);
        cnvxb[i]=Conv(2*i+1,xb,amu);
        if(i == 0) {
            cnvxa[3+i]=Conv(-2*i-1,xa,amu);
            cnvxb[3+i]=Conv(-2*i-1,xb,amu);
        } else {
            cnvxa[3+i]=cnvxa[i];
            cnvxb[3+i]=cnvxb[i];
        }
    }
    if(beam == -1) {
        d_db = cnvxa[0]*cnvxb[0] + cnvxa[1]*cnvxb[1] + cnvxa[2]*cnvxb[2];
        db_d = cnvxa[3]*cnvxb[3] + cnvxa[4]*cnvxb[4] + cnvxa[5]*cnvxb[5];
    } else if(beam == 1) {
        d_db = cnvxa[0]*cnvxb[3] + cnvxa[1]*cnvxb[4] + cnvxa[2]*cnvxb[5];
        db_d = cnvxa[3]*cnvxb[0] + cnvxa[4]*cnvxb[1] + cnvxa[5]*cnvxb[2];
    } else if(beam == 0) {
        double d_db_p = cnvxa[0]*cnvxb[3] + cnvxa[1]*cnvxb[4] + cnvxa[2]*cnvxb[5];
        double db_d_p = cnvxa[3]*cnvxb[0] + cnvxa[4]*cnvxb[1] + cnvxa[5]*cnvxb[2];
        cnvxb[0] = Conv(2,xb,amu); 
        cnvxb[3] = Conv(-2,xb,amu);
        double d_db_n = cnvxa[0]*cnvxb[3] + cnvxa[1]*cnvxb[4] + cnvxa[2]*cnvxb[5];
        double db_d_n = cnvxa[3]*cnvxb[0] + cnvxa[4]*cnvxb[1] + cnvxa[5]*cnvxb[2];

        d_db = (1-fractN)*d_db_p + fractN*d_db_n;
        db_d = (1-fractN)*db_d_p + fractN*db_d_n;
    }

    if(lepasy == 1) return d_db - db_d;
    else return d_db + db_d;
}

double Z0::FullCxfCxf(double b) {
    double bStar = b/(sqrt(1+pow(b/bMax,2)));
    double amu = C3/bStar;
    double d_db, db_d;
    double u_ub, ub_u;
    if(amu > ECM) return 0;
    double cnvxa[10], cnvxb[10];
    for(int i = 0; i < 5; i++) {
        cnvxa[i]=Conv(i+1,xa,amu);
        cnvxb[i]=Conv(i+1,xb,amu);
        if(i == 0) {
            cnvxa[5+i]=Conv(-i-1,xa,amu);
            cnvxb[5+i]=Conv(-i-1,xb,amu);
        } else {
            cnvxa[5+i]=cnvxa[i];
            cnvxb[5+i]=cnvxb[i];
        }
    }
    if(beam == -1) {
        d_db = cnvxa[0]*cnvxb[0] + cnvxa[2]*cnvxb[2] + cnvxa[4]*cnvxb[4];
        db_d = cnvxa[5]*cnvxb[5] + cnvxa[7]*cnvxb[7] + cnvxa[9]*cnvxb[9];
        u_ub = cnvxa[1]*cnvxb[1] + cnvxa[3]*cnvxb[3];
        ub_u = cnvxa[6]*cnvxb[6] + cnvxa[8]*cnvxb[8];
    } else if(beam == 1) {
        d_db = cnvxa[0]*cnvxb[5] + cnvxa[2]*cnvxb[7] + cnvxa[4]*cnvxb[9];
        db_d = cnvxa[5]*cnvxb[0] + cnvxa[7]*cnvxb[2] + cnvxa[9]*cnvxb[4];
        u_ub = cnvxa[1]*cnvxb[6] + cnvxa[3]*cnvxb[8];
        ub_u = cnvxa[6]*cnvxb[1] + cnvxa[8]*cnvxb[3];
    } else if(beam == 0) {
        double d_db_p = cnvxa[0]*cnvxb[5] + cnvxa[2]*cnvxb[7] + cnvxa[4]*cnvxb[9];
        double db_d_p = cnvxa[5]*cnvxb[0] + cnvxa[7]*cnvxb[2] + cnvxa[9]*cnvxb[4];
        double u_ub_p = cnvxa[1]*cnvxb[6] + cnvxa[3]*cnvxb[8];
        double ub_u_p = cnvxa[6]*cnvxb[1] + cnvxa[8]*cnvxb[3];
        cnvxb[0] = Conv(2,xb,amu); 
        cnvxb[5] = Conv(-2,xb,amu);
        cnvxb[1] = Conv(1,xb,amu); 
        cnvxb[6] = Conv(-1,xb,amu);
        double d_db_n = cnvxa[0]*cnvxb[5] + cnvxa[2]*cnvxb[7] + cnvxa[4]*cnvxb[9];
        double db_d_n = cnvxa[5]*cnvxb[0] + cnvxa[7]*cnvxb[2] + cnvxa[9]*cnvxb[4];
        double u_ub_n = cnvxa[1]*cnvxb[6] + cnvxa[3]*cnvxb[8];
        double ub_u_n = cnvxa[6]*cnvxb[1] + cnvxa[8]*cnvxb[3];

        d_db = (1-fractN)*d_db_p + fractN*d_db_n;
        db_d = (1-fractN)*db_d_p + fractN*db_d_n;
        u_ub = (1-fractN)*u_ub_p + fractN*u_ub_n;
        ub_u = (1-fractN)*ub_u_p + fractN*ub_u_n;
    }

    d_db *= zeff[0];
    db_d *= zeff[0];
    u_ub *= zeff[1];
    ub_u *= zeff[1];

    if(lepasy == 1) return u_ub+d_db-ub_u-db_d;
    else return u_ub+d_db+ub_u+db_d;
}

double Process::Conv(int pid, double x, double amu) {
    if(iProc == 0) {
        double conv = ConvQ(pid, x, amu) + ConvG(0, x, amu); // + ConvGG(0, x, amu) + ConvQQ(pid, x, amu);
        // for(int i = -5; i < 5; i++) {
        //     if(i!=0 && i!=pid) {
        //        conv += ConvQQP(i, x, amu);
        //     }
        // }
        return conv;
    } else if(iProc == 1) {
        return ConvQ(pid, x, amu);
    } else if(iProc == 2) {
        return ConvG(0, x, amu);
    } else if(iProc == 3) {
        return ConvGG(0, x, amu);
    } else if(iProc == 4) {
        return ConvQQ(pid, x, amu);
    } else if(iProc == 5) {
        double conv;
        for(int i = -5; i < 5; i++) {
            if(i!=0 && i!=pid) conv += ConvQQP(pid, x, amu);
        }
    } else {
        error(" Invalid iProc", procError);
    }
}

double Process::ConvQ(int pid, double x, double amu) {
    double fpdf = pdf -> Apdf(pid, x, amu);
    double cjj0xfj, cjj1xfj, cjj2xfj;
    double alpi = pdf->Alpi(amu);

    if(resumType == 1) {
        if(C == 0) {
            return fpdf;
        } else if(C==1) {
            cjj0xfj = fpdf;

            double cjj1xfj1 = 0.25*CF*(pi2-8)*fpdf*alpi;
            double uplim = 1.0;
            double dnlim = x;
            auto boundCjxfj = std::function<double(double)>(std::bind(&Process::Cjxfj,this,pid,x,amu,std::placeholders::_1));
            Integrate cjxfjInt(boundCjxfj);
            double cjj1xfj2 = cjxfjInt.Integral(dnlim, uplim,aerr);
            double cjj1xfj3 = 0;
            if(iCFlags > 4) {
                cjj1xfj1+=CF*(9.0/16.0-pow(log(C1/2.0/C2)-3.0/4.0+EULER,2))*fpdf*alpi;
                cjj1xfj3 = -(log(C3/2.0)+EULER)*Splitting(pid,x,amu)*alpi;
            }
            cjj1xfj=cjj1xfj1+cjj1xfj2+cjj1xfj3;

            return cjj0xfj+cjj1xfj;
        } else if(C==2) {
            cjj0xfj = fpdf;

            double cjj1xfj1 = 0.25*CF*(pi2-8)*fpdf*alpi;
            double uplim = 1.0;
            double dnlim = x;
            auto boundCjxfj = std::function<double(double)>(std::bind(&Process::Cjxfj,this,pid,x,amu,std::placeholders::_1));
            Integrate cjxfjInt(boundCjxfj);
            double cjj1xfj2 = cjxfjInt.Integral(dnlim, uplim,aerr);
            double cjj1xfj3 = 0;
            if(iCFlags > 4) {
                cjj1xfj1+=CF*(9.0/16.0-pow(log(C1/2.0/C2)-3.0/4.0+EULER,2))*fpdf*alpi;
                cjj1xfj3 = -(log(C3/2.0)+EULER)*Splitting(pid,x,amu)*alpi;
            }
            cjj1xfj=cjj1xfj1+cjj1xfj2+cjj1xfj3;
            
            double cjj2xfj2 = (CA*CF*(7.0*ZETA3/2.0-101/27.0)+CF*nf*(14/27.0))*Splitting(pid,x,amu)*alpi*alpi;

            return cjj0xfj+cjj1xfj+cjj2xfj2;
        } else {
            error(" Invalid C value", convError);
        }
    } else if(resumType == 2) {
        if(C == 0) {
            return fpdf;
        } else if(C==1) {
            cjj0xfj = fpdf;

            double uplim = 1.0;
            double dnlim = x;
            auto boundCjxfj = std::function<double(double)>(std::bind(&Process::CjxfjCfg,this,pid,x,amu,std::placeholders::_1));
            Integrate cjxfjInt(boundCjxfj);
            double cjj1xfj2 = cjxfjInt.Integral(dnlim, uplim,aerr);
            double cjj1xfj3 = 0;
            if(iCFlags > 4) {
                cjj1xfj2+=CF*(9.0/16.0-pow(log(C1/2.0/C2)-3.0/4.0+EULER,2))*fpdf*alpi;
                cjj1xfj3 = -(log(C3/2.0)+EULER)*Splitting(pid,x,amu)*alpi;
            }
            cjj1xfj=cjj1xfj2+cjj1xfj3;

            return cjj0xfj+cjj1xfj;
        } else if(C==2) {
            cjj0xfj = fpdf;

            double uplim = 1.0;
            double dnlim = x;
            auto boundCjxfj = std::function<double(double)>(std::bind(&Process::Cjxfj,this,pid,x,amu,std::placeholders::_1));
            Integrate cjxfjInt(boundCjxfj);
            double cjj1xfj2 = cjxfjInt.Integral(dnlim, uplim,aerr);
            double cjj1xfj3 = 0;
            if(iCFlags > 4) {
                cjj1xfj2+=CF*(9.0/16.0-pow(log(C1/2.0/C2)-3.0/4.0+EULER,2))*fpdf*alpi;
                cjj1xfj3 = -(log(C3/2.0)+EULER)*Splitting(pid,x,amu)*alpi;
            }
            cjj1xfj=cjj1xfj2+cjj1xfj3;
            
            double cjj2xfj2 = 1/864.0*(8*CF)*Splitting(pid,x,amu)*(28*nf+CA*(-202+189*ZETA3))*alpi*alpi;

            return cjj0xfj+cjj1xfj+cjj2xfj2;
        } else {
            error(" Invalid C value", convError);
        }
    } else {
        error(" Invalid resummation formalism", resumError);
    }
}

double Process::ConvG(int pid, double x, double amu) {
    if(resumType == 1) {
        if(C==0) return 0;
        else if(C>=1) {
            double uplim = 1.0;
            double dnlim = x;
            auto boundCjxfg = std::function<double(double)>(std::bind(&Process::Cjxfg,this,pid,x,amu,std::placeholders::_1));
            Integrate cjxfgInt(boundCjxfg);
            double cjg1xfg = cjxfgInt.Integral(dnlim, uplim,aerr);
            return cjg1xfg;
        }
    } else if(resumType == 2) {
        if(C==0) return 0;
        else if(C>=1) {
            double uplim = 1.0;
            double dnlim = x;
            auto boundCjxfg = std::function<double(double)>(std::bind(&Process::CjxfgCfg,this,pid,x,amu,std::placeholders::_1));
            Integrate cjxfgInt(boundCjxfg);
            double cjg1xfg = cjxfgInt.Integral(dnlim, uplim,aerr);
            return cjg1xfg;
        }
    } else {
        error(" Invalid resummation formalism", resumError);
    }

}

double Process::ConvQQP(int pid, double x, double amu) {
    if(resumType == 1) {
        if(C<2) return 0;
        else {
            double uplim = 1.0;
            double dnlim = x;
            auto boundCjxfq = std::function<double(double)>(std::bind(&Process::Cjxfqqp,this,pid,x,amu,std::placeholders::_1));
            Integrate cjxfqInt(boundCjxfq);
            double cjq1xfq = cjxfqInt.Integral(dnlim, uplim,aerr);
            return cjq1xfq;
        }
    } else if(resumType == 2) {
        if(C<2) return 0;
        else {
            double uplim = 1.0;
            double dnlim = x;
            auto boundCjxfq = std::function<double(double)>(std::bind(&Process::CjxfqqpCfg,this,pid,x,amu,std::placeholders::_1));
            Integrate cjxfqInt(boundCjxfq);
            double cjq1xfq = cjxfqInt.Integral(dnlim, uplim,aerr);
            return cjq1xfq;
        }
    } else {
        error(" Invalid resummation formalism", resumError);
    }
}

double Process::ConvQQ(int pid, double x, double amu) {
    if(resumType == 1) {
        if(C<2) return 0;
        else {
            double uplim = 1.0;
            double dnlim = x;
            auto boundCjxfq = std::function<double(double)>(std::bind(&Process::Cjxfqq,this,pid,x,amu,std::placeholders::_1));
            Integrate cjxfqInt(boundCjxfq);
            double cjq1xfq = cjxfqInt.Integral(dnlim, uplim,aerr);
            return cjq1xfq;
        }
    } else if(resumType == 2) {
        if(C<2) return 0;
        else {
            double uplim = 1.0;
            double dnlim = x;
            auto boundCjxfq = std::function<double(double)>(std::bind(&Process::CjxfqqCfg,this,pid,x,amu,std::placeholders::_1));
            Integrate cjxfqInt(boundCjxfq);
            double cjq1xfq = cjxfqInt.Integral(dnlim, uplim,aerr);
            return cjq1xfq;
        }
    } else {
        error(" Invalid resummation formalism", resumError);
    }
}

double Process::ConvGG(int pid, double x, double amu) {
    if(resumType == 1) {
        if(C<2) return 0;
        else {
            double uplim = 1.0;
            double dnlim = x;
            auto boundCjxfq = std::function<double(double)>(std::bind(&Process::Cjxfgg,this,pid,x,amu,std::placeholders::_1));
            Integrate cjxfqInt(boundCjxfq);
            double cjq1xfq = cjxfqInt.Integral(dnlim, uplim,aerr);
            return cjq1xfq;
        }
    } else if(resumType == 2) {
        if(C<2) return 0;
        else {
            double uplim = 1.0;
            double dnlim = x;
            auto boundCjxfq = std::function<double(double)>(std::bind(&Process::CjxfggCfg,this,pid,x,amu,std::placeholders::_1));
            Integrate cjxfqInt(boundCjxfq);
            double cjq1xfq = cjxfqInt.Integral(dnlim, uplim,aerr);
            return cjq1xfq;
        }
    } else {
        error(" Invalid resummation formalism", resumError);
    }
}

double Process::Cjxfj(int pid, double x, double amu, double z) {
    double fpdf = pdf -> Apdf(pid,z,amu);
    double alpi = pdf -> Alpi(amu);

    double y = x/z;

    double t1 = 1.0/z;
    double t2 = 0.5*CF*(1.0-y*y)*alpi;
    if(C == 2) {
        t2 += (((CA*CF*(-1.0/4.0*(11-3*y*y)*ZETA3)-1.0/48.0*(-y*y+12.0*y+11)*log(y)*log(y)
                - 1.0/36.0*(83*y*y-36*y+29)*log(y)+pi2*y/4+(1+y*y)*(-xLi(3,1-y)/2.0
                + xLi(3,y)-xLi(2,y)*log(y)/2.0-1/2.0*xLi(2,y)*log(1-y)-1.0/24.0*pow(log(y),3)
                - 1/2.0*pow(log(1-y),2)*log(y)+1/12.0*pi2*log(1-y)-pi2/8.0))
            + CF*CF*(1/8.0*(-2*y*y+2*y+3)*log(y)*log(y)+1.0/4.0*(17*y*y-13*y+4)*log(y)+(1+y*y)*(xLi(3,1-y)/2.0
                - 5*xLi(3,y)/2.0+0.5*xLi(2,y)*log(1-y)+1.5*xLi(2,y)*log(y)+0.75*log(y)*pow(log(1-y),2)+0.25*pow(log(y),2)*log(1-y)
                - 1.0/12.0*pi2*log(1-y)+5*ZETA3/2.0))
            + CF*nf*(1+y*y)/72.0*(log(y)*(3*log(y)+10)))*(1.0/(1.0-y))
            + (CA*CF*(0.5*xLi(2,y)+0.5*log(1-y)*log(y))
            - CF*CF*(xLi(2,y)+1.5*log(1-y)*log(y)-2*pi2/3.0+29.0/4.0+1.0/4.0*(pi2-10)))*(1-y)
            + CA*CF*((y+100)/27.0+0.25*y*log(1-y))
            + CF*CF*(1/24.0*(1+y)*pow(log(y),3)-y/4*log(1-y)+0.25*(1+y)*log(y))
            + CF*(1/y)*(1-y)*(2*y*y-y+2)*(xLi(2,y)/6+1/6.0*log(1-y)*log(y)-pi2/36)+1/(216*y)*(1-y)
                * (136*y*y-143*y+172)-1.0/48.0*(8*y*y+3*y+3)*log(y)*log(y)+1.0/36.0*(32*y*y-30*y+21)*log(y)
                + 1.0/24.0*(1+y)*pow(log(y),3)
            + CF*nf*(1.0/108.0*(-19*y-37)))*alpi*alpi;
    }

    return t1*t2*fpdf;
}

double Process::CjxfjCfg(int pid, double x, double amu, double z) {
    double fpdf = pdf -> Apdf(pid,z,amu);
    double alpi = pdf -> Alpi(amu);

    double y = x/z;

    double t1 = 1.0/z;
    double t2 = 0.5*CF*(1-y);
    double t3 = 0;
    if(C==2) {
        t3 = -(CF*CF*(-18+2*pi2)*(1-y))/4.0-(1+y)*log(y)
           + (CF*nf*((-37-19*y)/108.0 + ((1+y*y)*log(y)*(10+3*log(y)))/(72.0*(1-y)))
           + CF*(((1-y)*(172-143*y+136*y*y))/(216*y)+((21-30*y+32*y*y)*log(y))/36.0+((1+y)*log(y)*log(y))/24.0
               - ((3+3*y+8*y*y)*log(y)*log(y))/48.0+((1-y)*(2-y+2*y*y)*(-pi2/36.0+(log(1-y)*log(y))/6.0+xLi(2,x)/6.0))/y)
           + CF*CF*(-(y*log(1-y))/4.0+((1+y)*pow(log(y),3))/24.0+(((4-13*y+17*y*y)*log(y))/4.0+((3+2*y-2*y*y)*log(y)*log(y))/8.0)/(1-y)
               + (1-y)*(-7.25+(2*pi2)/3.0-(3*log(1-y)*log(y))/2.0-xLi(2,y))+((1+y*y)*(-(pi2*log(1-y))/12.0+(3*pow(log(1-y),2)*log(y))/4.0
               + (log(1-y)*log(y)*log(y))/4.0+(log(1-y)*xLi(2,y))/2.0 + (3*log(y)*xLi(2,y))/2.0+xLi(3,1-y)/2.0-(5*xLi(3,y))/2.0+(5*ZETA3)/2.0))/(1-y))
           + CA*CF*((100+y)/27.0+(y*log(1-y))/4.0+(1-y)*((log(1-y)*log(y))/2.0+xLi(2,y)/2.0)+((1+y*y)*(-pi2/8.0+(pi2*log(1-y))/12.0-(pow(log(1-y),2)*log(x))/2.0
               - pow(log(y),3)/24.0-(log(1-y)*xLi(2,y))/2.0-(log(y)*xLi(2,y))/2.0-xLi(3,1-y)/2.0+xLi(3,y)))/(1-y)+((pi2*y)/4.0-((29-36*y+83*y*y)*log(y))/36.0
               - ((11+12*y-y*y)*log(y)*log(y))/48.0-((11-3*y*y)*ZETA3)/4.0)/(1-y)))/2.0;
    }
    
    return t1*(t2*alpi+t3*alpi*alpi)*fpdf;
}

double Process::Cjxfg(int pid, double x, double amu, double z) {
    double alpi = pdf -> Alpi(amu);
    double y = x/z;
    double fpdf = pdf -> Apdf(pid,y,amu);

    double t1=1.0/z;
    double t2=0.5*z*(1-z);

    if(iCFlags>4) {
        t2 -= 0.5*(log(C3/2.0)+EULER)*(z*z+pow(1-z,2));
    }

    t2*=alpi;

    if(C==2){
        double caTerm=-1.0/(12-z)*(1-z)*(11*z*z-z+2)*xLi(2,1-z)+(2*z*z-2*z+1)*(xLi(3,1-z)/8-1/8.0*xLi(2,1-z)*log(1-z)+1.0/48.0*pow(log(1-z),3))
                     + (2*z*z+2*z+1)*(3*xLi(3,-z)/8.0+xLi(3,1.0/(1+z))/4.0-xLi(2,-z)*log(z)/8.0-1.0/24.0*pow(log(1+z),3)+1.0/16.0*log(z)*log(z)*log(1+z)
                     + 1.0/48.0*pi2*log(1+z))+1.0/4.0*z*(1+z)*xLi(2,-z)+z*xLi(3,z)-0.5*z*xLi(2,1-z)*log(z)-z*xLi(2,z)*log(z)-3.0/8.0*(2*z*z+1)*ZETA3-149.0/216.0*z*z
                     - 1.0/96.0*(44*z*z-12*z+3)*log(z)*log(z)+1.0/72.0*(68*z*z+6*pi2*z-30*z+21)*log(z)+pi2*z/24.0+43*z/48.0+43.0/(108*z)+1.0/48.0*(2*z+1)*pow(log(z),3)
                     - 0.5*z*log(1-z)*log(z)*log(z)-1.0/8.0*(1-z)*z*log(1-z)*log(1-z)+0.25*z*(1+z)*log(1+z)*log(z)+1.0/16.0*(3-4*z)*z*log(1-z)-35.0/48.0;

        double cfTerm=(2*z*z-2*z+1)*(ZETA3-xLi(3,1-z)/8.0-xLi(3,z)/8.0+xLi(2,1-z)*log(1-z)/8.0+xLi(2,z)*log(z)/8.0-1.0/48.0*pow(log(1-z),3)
                     + 1.0/16.0*log(z)*pow(log(1-z),2)+1.0/16.0*log(z)*log(z)*log(1-z))-3.0*z*z/8.0-1.0/96.0*(4*z*z-2*z+1)*pow(log(z),3)
                     + 1.0/64.0*(-8*z*z+12*z+1)*pow(log(z),2)+1.0/32.0*(-8*z*z+23*z+8)*log(z)+5.0/24.0*pi2*(1-z)*z+11*z/32.0+1.0/8.0*(1-z)*z*pow(log(1-z),2)
                     - 0.25*(1-z)*z*log(1-z)*log(z)-1.0/16.0*(3-4*z)*z*log(1-z)-9.0/32.0-0.25*(z*log(z)+0.5*(1-z*z)+(pi2/2.0-4)*z*(1-z));

        t2+=(CA*caTerm+CF*cfTerm)*alpi*alpi;
    }

    double tmp2 = t1*t2;
    if(fabs(tmp2) < 1E-16) return 0;

    return tmp2*fpdf;
}

double Process::CjxfgCfg(int pid, double x, double amu, double z) {
    double alpi = pdf -> Alpi(amu);
    double y = x/z;
    double fpdf = pdf -> Apdf(pid,y,amu);

    double t1=1.0/z;
    double t2=0.5*z*(1-z);

    if(iCFlags>4) {
        t2 -= 0.5*(log(C3/2.0)+EULER)*(z*z+pow(1-z,2));
    }

    t2*=alpi;

    double t3 = 0;
    if(C==2){
        t3=-(CF*((-8+pi2)*(1-z)*z+(1-z*z)/2.0+z*log(z)))/4.0
          + CA*(-0.7291666666666 + 43/(108*z)+(43*z)/48.0+(pi2*z)/24.0-(149*z*z)/216.0+((3-4*z)*z*log(1-z))/16.0
          - ((1-z)*z*pow(log(1-z),2))/8.0+((21-30*z+6*pi2*z+68*z*z)*log(z))/72.0-((3-12*z+44*z*z)*log(z)*log(z))/96.0
          - (z*log(1-z)*log(z)*log(z))/2.0+((1+2*z)*pow(log(z),3))/48.0+(z*(1+z)*log(z)*log(1+z))/4.0+(z*(1+z)*xLi(2,1-z))/4.0
          - ((1-z)*(2-z+11*z*z)*xLi(2,1-z))/(12*z)-(z*pow(log(1-z),3)/48.0-(log(1-z)*xLi(2,1-z))/8.0+xLi(3,1-z)/8.0)+z*xLi(2,z)
          + (1+2*z+2*z*z)*((pi2*log(1+z))/48.0+(log(z)*log(z)*log(1+z))/16.0-pow(log(1+z),3)/24.0-(log(z)*xLi(2,-z))/8.0
          + (3*xLi(3,-z))/8.0+xLi(3,1/(1+z))/4.0)-(3*(1+2*z*z)*ZETA3)/8.0)+CF*(-0.28125+(11*z)/32.0+(5*pi2*(1-z)*z)/24.0
          - (3*z*z)/8.0-((3-4*z)*z*log(1-z))/16.0+((1-z)*z*log(1-z)*log(1-z))/8.0+((8+23*z-8*z*z)*log(z))/32.0-((1-z)*z*log(1-z)*log(z))/4.0
          + ((1+12*z-8*z*z)*log(z)*log(z))/64.0-((1-2*z+4*z*z)*log(z)*log(z))/96.0+(1-2*z+2*z*z)*(-pow(log(1-z),3)/48.0+(pow(log(1-z),2)*log(z))/16.0
          + (log(1-z)*log(z)*log(z))/16.0+(log(1-z)*xLi(2,1-z))/8.0+(log(z)*xLi(2,z))/8.0-xLi(3,1-z)/8.0-xLi(3,z)/8.0+ZETA3));
    }

    double ttot = t2+t3*alpi*alpi;

    double tmp2 = t1*ttot;
    if(fabs(tmp2) <= 1E-16) return 0;

    return tmp2*fpdf;
}

double Process::Cjxfqqp(int pid, double x, double amu, double z) {
    double alpi = pdf -> Alpi(amu);
    double y = x/z;
    double fpdf = pdf -> Apdf(pid,y,amu);

    double t1=1.0/z;

    double t2=CF*(1.0/(12.0*z)*(1-z)*(2.0*z*z-z+2.0)*(xLi(2,z)+log(1-z)*log(z)-pi2/6.0)+(1.0/(432*z))*(1-z)*(136*z*z-143*z+172)
             +(1.0/48.0)*(1+z)*pow(log(z),3)-(1.0/96.0)*(8.0*z*z+3*z+3)*log(z)*log(z)+(1.0/72.0)*(32.0*z*z-30*z+21)*log(z));

    return t1*t2*fpdf;
}

double Process::Cjxfqq(int pid, double x, double amu, double z) {
    double alpi = pdf -> Alpi(amu);
    double y = x/z;
    double fpdf = pdf -> Apdf(pid,y,amu);

    double t1=1.0/z;

    double t2=CF*(CF-0.5*CA)*((1.0+z*z)/(1+z)*(3*xLi(3,-z)/2.0+xLi(3,z)+xLi(3,1/(1+z))-xLi(2,-z)*log(z)/2.0-xLi(2,z)*log(z)/2.0
             -1.0/24.0*pow(log(z),3)-1.0/6.0*pow(log(1+z),3)+0.25*log(1+z)*log(z)*log(z)+pi2/12*log(1+z)-3*ZETA3/4.0)
             +(1-z)*(xLi(2,-z)/2.0+0.5*log(1-z)*log(z)+15.0/8.0)-0.5*(1+z)*(xLi(2,-z)+log(z)*log(1+z))+pi2/24.0*(z-3)+1.0/8.0*(11*z+3)*log(z))
             +CF*(1.0/(12*z)*(1.0-z)*(2*z*z-z+2)*(xLi(2,z)+log(1-z)*log(z)-pi2/6.0)+1.0/(432*z)*(1-z)*(136*z*z-143*z+172)-1.0/96.0*(8*z*z+3*z+3)*pow(log(z),2)
             +1.0/72.0*(32*z*z-30*z+21)*log(z)+1/48.0*(1+z)*pow(log(z),3));

    return t1*t2*fpdf;
}

double Process::Cjxfgg(int pid, double x, double amu, double z) {
    double alpi = pdf -> Alpi(amu);
    double y = x/z;
    double fpdf = pdf -> Apdf(pid,y,amu);

    double t1=1.0/z;
    
    double t2=-z/2.0*(1-z+0.5*(1+z)*log(z));

    return t1*t2*fpdf;
}

double Process::Splitting(int pid, double x, double amu) {
    double uplim = 1.0;
    double dnlim = x;

    auto boundSplit = std::function<double(double)>(std::bind(&Process::Split,this,pid,x,amu,std::placeholders::_1));
    Integrate splitInt(boundSplit);
    double split = splitInt.Integral(dnlim, uplim,aerr);
    
    double fpdf = pdf -> Apdf(pid, x, amu);
    split += fpdf*Split2(x); 
   
    return split;
}

double Process::Split(int pid, double x, double amu, double z){
    double y = x/z;
    double fpdf1 = pdf -> Apdf(pid,y,amu);
    double fpdf2 = pdf -> Apdf(pid,x,amu);

    double t1 = fpdf1/z - fpdf2;
    double t2 = CF*(1+z*z)/(1-z);

    return t1*t2;
}

double Process::Split2(double x) {
    return CF*(-2.0*log(1-x)-x-0.5*x*x);
}
