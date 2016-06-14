#include "Process.hh"
#include "utility.hh"

#define pi M_PI
#define pi2 pi*pi
#define NC 3.0
#define CA NC
#define CF (NC*NC-1)/(2*NC)
#define EULER 0.577215664901
#define ZETA3 1.2020569032
#define B0 2.0*exp(-EULER)

std::map<std::string,double> Process::ABSetup(PartType parts) {
    typedef PartType PT;
    std::map<std::string,double> ABCoefficients;
    double beta0 = (11*CA-2*nf)/(12*pi);
    double beta1 = (17*NC*NC-5*NC*nf-3*CF*nf)/6.0;
    double K = (67.0/18.0 - pi2/6.0)*CA-5.0/9.0*nf-4.0*beta0*log(B0/C1);
    double gamma;
    switch(parts){
        case PT::gg:
            gamma = (-64.0/3.0-24*ZETA3)*CA*CA+16.0/3.0*CA*nf+4*CF*nf;
            ABCoefficients["A1"] = CA;
            ABCoefficients["A2"] = 0.5*CA*K;
            ABCoefficients["A3"] = CF*CF*nf*0.5*(ZETA3-55.0/48.0)-CF*nf*nf/108.0+CA*CA*CF*(11*ZETA3/24.0+11*pow(pi,4)/720.0-67.0*pi2/216+245/96.0)
                +CA*CF*nf*(-7.0*ZETA3/12.0+5.0*pi2/108-209/432);
            ABCoefficients["A3"] = ABCoefficients["A3"]*CA/CF-2*ABCoefficients["A2"]*2*beta0*log(B0/C1)-pow(2*beta0,2)*ABCoefficients["A1"]*pow(log(B0/C1),2)
                -ABCoefficients["A1"]/2.0*beta1*log(B0/C1);
            ABCoefficients["B1"] = -1.0/6.0*(11*CA-2*nf);
            ABCoefficients["B2"] = gamma/16.0+pi*beta0*CA*pi2/6.0; 
            break;
        case PT::qq:
            gamma = (-3+24*pi2/6.0-48*ZETA3)*CF*CF+(-17/3.0-88/3.0*pi2/6.0+24*ZETA3)*CF*CA+(2.0/3.0+16.0/3.0*pi2/6.0)*CF*nf;
            ABCoefficients["A1"] = CF;
            ABCoefficients["A2"] = 0.5*CF*K;
            ABCoefficients["A3"] = CF*CF*nf*0.5*(ZETA3-55.0/48.0)-CF*nf*nf/108.0+CA*CA*CF*(11*ZETA3/24.0+11*pow(pi,4)/720.0-67.0*pi2/216+245/96.0)
                +CA*CF*nf*(-7.0*ZETA3/12.0+5.0*pi2/108-209/432);
            ABCoefficients["A3"] = ABCoefficients["A3"]-2*ABCoefficients["A2"]*2*beta0*log(B0/C1)-pow(2*beta0,2)*ABCoefficients["A1"]*pow(log(C2*B0/C1),2)
                -ABCoefficients["A1"]/2.0*beta1*log(C2*B0/C1);
            ABCoefficients["B1"] = CF*(-3.0/2.0-2.0*log(C2*B0/C1));
            ABCoefficients["B2"] = gamma/16.0+pi*beta0*CF*pi2/6.0; 
            break;
    }
}

double Process::CxFQ(int pid, double x, double mu, double z){
    double fpdf = pdf -> Apdf(pid,z,mu);
    double alpi = pdf -> Alphas(mu)/pi;
    double y = x/z;

    double t1=1.0/z;
    double t2=0.5*CF*(1-y);
    double t3=0;
    if(C > 1) {
        t3 = CA*CF*((1+y*y)/(1-y)*(-xLi(3,1-y)/2+xLi(3,y)-xLi(2,y)*log(y)/2-0.5*xLi(2,y)*log(1-y)-1.0/24.0*pow(log(y),3)-0.5*pow(log(1-y),2)*log(y)
           +1.0/12.0*pi2*log(1-y)-pi2/8)+1/(1-y)*(-0.25*(11-3*y*y)*ZETA3-1.0/48.0*(-y*y+12*y+11)*pow(log(y),2)-1.0/36.0*(83*y*y-36*y+29)*log(y)+pi2*y/4)
           +(1-y)*(xLi(2,y)/2+0.5*log(1-y)*log(y))+(y+100)/27.0+0.25*y*log(1-y));
        t3 += CF*CF*((1+y*y)/(1-y)*(xLi(3,1-y)/2.0-5*xLi(3,y)/2.0+0.5*xLi(2,y)*log(1-y)+3*xLi(2,y)*log(y)/2+0.75*log(y)*pow(log(1-y),2)+0.25*pow(log(y),2)*log(1-y)
           -1.0/12.0*pi2*log(1-y)+5*ZETA3/2.0)+(1-y)*(-xLi(2,y)-1.5*log(1-y)*log(y)+2*pi2/3-29.0/4.0)+1/24.0*(1+y)*pow(log(y),3)
           +1/(1-z)*(1.0/8.0*(-2*y*y+2*y+3)*pow(log(y),2)+0.25*(17*y*y-13*y+4)*log(y))-y/4*log(1-y));
        t3 += CF*(1/y*(1-y)*(2*y*y-y+2)*(xLi(2,y)/6+1.0/6.0*log(1-y)*log(y)-pi2/36)+1/(216*y)*(1-y)*(136*y*y-143*y+172)-1.0/48.0*(8*y*y+3*y+3)*pow(log(y),2)
           +1.0/36.0*(32*y*y-30*y+21)*log(y)+1.0/24.0*(1+y)*pow(log(y),3));
        t3 -= CF/4.0*(y*log(y)+0.5*(1-y*y)+(pi2-8)*y*(1-y));
        t3 /= 2;
    }
    t2 += t3*alpi;
    return t1*t2*alpi*fpdf;
}

double Process::CxFG(int pid, double x, double mu, double z){
    double alpi = pdf -> Alphas(mu)/pi;
    double y = x/z;
    double fpdf = pdf -> Apdf(pid,y,mu);

    double t1=1.0/z;
    double t2=0.5*z*(1-z);
    double t3=0;
    if(C > 1) {
        t3 = CA*(-1/(12*y)*(1-y)*(11*y*y-y+2)*xLi(2,1-y)+(2*y*y-2*y+1)*(xLi(3,1-y)/8-xLi(2,1-y)*log(1-y)/8+pow(log(1-y),3)/48)
           + (2*y*y+2*y+1)*(3*xLi(3,-y)/8+xLi(3,1/(1+y))/4.0-xLi(2,-y)*log(y)/8-pow(log(1+y),3)/24+pow(log(y),2)*log(1+y)+pi2/48*log(1+y))
           +0.25*y*(1+y)*xLi(2,-y)+y*xLi(3,y)-0.5*y*xLi(2,1-y)*log(y)-y*xLi(2,y)*log(y)-3.0/8.0*(2*y*y+1)*ZETA3-149*y*y/216.0-(44*y*y-12*y+3)/96*pow(log(y),2)
           +(68*y*y+6*pi2*y-30*y+21)/72.0*log(y)+pi2*y/24.0+43*y/48.0+43/(108*y)+(2*y+1)/48.0*pow(log(y),3)-0.5*y*log(1-y)*pow(log(y),2)-(1-y)/8.0*y*pow(log(1-y),2)
           +0.25*y*(1+y)*log(1+y)*log(y)+(3-4*y)/16.0*y*log(1-y)-35.0/48.0);
        t3 += CF*((2*y*y-2*y+1)*(ZETA3-xLi(3,1-y)/8.0-xLi(3,y)/8.0+xLi(2,1-y)*log(1-y)/8.0+xLi(2,y)*log(y)/8.0-pow(log(1-y),3)/48.0
           +log(y)*pow(log(1-y),2)/16.0+pow(log(y),2)*log(1-y)/16.0)-3*y*y/8.0-(4*y*y-2*y+1)/96.0*pow(log(y),3)+(-8*y*y+12*y+1)/64.0*pow(log(y),2)
           +(-8*y*y+23*y+8)/32.0*log(y)+5*pi2/24.0*(1-y)*y+11*y/32.0+(1-y)*y/8.0*pow(log(1-y),2)-0.25*(1-y)*y*log(1-y)*log(y)-(3-4*y)*y/16.0*log(1-y)-9.0/32.0);
    }
    t2 += t3*alpi;

    return t1*t2*alpi*fpdf;
}

void Process::InitConstants(Settings *s){
    LTO = s -> GetLTO();
    beam = s -> GetBeam();
    kinCorr = s -> GetKinCorr();
    resumType = s -> GetResumType();
    A = s -> GetA();
    B = s -> GetB();
    C = s -> GetC();
    FSR = s -> GetFSR();
    iFast = s -> GetFast();
    iNonPert = s -> GetNonPert();
    iCFlags = s -> GetCFlags();
    iProc = s -> GetProc();
    ngag = s -> GetNgag();
    fractN = s -> GetFractN();
    ECM = s -> GetECM();
    R = s -> GetR();
    bMax = s -> GetBMax();
    for(int i = 0; i < 3; i++) g[i] = s -> GetG(i);
    Q0 = s -> GetQ0();
    md = s -> GetM(1);
    mu = s -> GetM(2);
    ms = s -> GetM(3);
    mc = s -> GetM(4);
    mb = s -> GetM(5);


    double r2 = sqrt(2);

    hbarc2=0.38937966*1E9;
    gmu=1.16637E-5;
    ewAlpha=1.0/137.0359895;

    mw=s->GetMW();
    mz=s->GetMZ();
    mt=s->GetMT();

    mw2=pow(mw,2);
    mz2=pow(mz,2);

    ewDelA=0.0591+40.0/9.0*ewAlpha/pi*log(mz/91.187);

    ewAMZ=ewAlpha/(1.0-ewDelA);
    ewA=pi*ewAlpha/r2/gmu;

//    double alpiMT =  alpi(mt);

    ewDelRho = 3.0*gmu*pow(mt,2)/8/r2/pi2;
//    ewDelRho *= (1-2.0/3.0*(pi2/3+1)*alpiMT);
    ewRho = 1.0/(1.0-ewDelRho);

    //On-shell scheme
    sw2 = 1.0-mw2/mz2;
    sw = sqrt(sw2);
    cw2 = 1-sw2;
    cw = sqrt(cw2);

    //Calculate delta_r using Mw
    A02 = pi*ewAMZ/r2/gmu;
    ewDelR = 1 - A02/mw2/sw2;

    ewDelKA = ewDelA - ewDelR;

    sw2EffMz = 0.23143;
    sw2Eff = sw2EffMz;

    swEff = sqrt(sw2Eff);
    cwEff = sqrt(1-sw2Eff);
    twEff = swEff/cwEff;

    aem = r2*mw2*gmu*sw2/pi;
    aemEZ=1.0/128.937;
    alphaEmMz = ewAMZ;
    gWeak2 = aem*4*pi/sw2;
    gWeak = sqrt(gWeak2);
    gFermi = pi*aem/r2/sw2/mw2;

    // L/R Quark Couplings
    QU = 2.0/3.0;
    QD = -1.0/3.0;
    XLU = 1.0-2.0*sw2Eff*QU;
    XLD = -1.0-2.0*sw2Eff*QD;
    XRU = -2.0*QU*sw2Eff;
    XRD = -2.0*QD*sw2Eff;

    QE = -1.0;
    XLE = -1.0-2.0*sw2Eff*QE;
    XRE = -2.0*QE*sw2Eff;

    wCoupl = r2*mw2*gmu/2.0;
    zCoupl = pi*alphaEmMz/sw2/cw2;
    aCoupl = r2*mw2*gmu*2*sw2;
    hCoupl = r2*gmu*pi/576;

    gamW = gFermi*pow(mw,3)/6/pi/r2*9;
    gamW2 = gamW*gamW;

//  double alphasMw = alpi(mw)*pi;


}

void Process::ABSetup(int nf) {
    TR = (double)nf/2.0;
    beta1 = (11*CA-4*TR)/12.0;
    beta2 = (17*NC*NC-5*NC*nf-3*CF*nf)/6.0;

    GetSudakov(nf);
}

void ZU::GetSudakov(int nf) {
    UniversalSud(0,nf);
    double tr = nf/2.0;
    double b2 = 0.5*CF*CF*(pi2-3.0/4.0-12.0*ZETA3)+0.5*CF*CA*(11*pi2/9.0-193/12.0+6*ZETA3)+0.5*CF*tr*(-4.0*pi2/9.0+17.0/3.0)
              + 2.0*CF*(-((67.0/18.0-pi2/6.0)*NC-5.0/9.0*nf)*log(C2*B0/C1)+2.0*beta1*(pow(log(B0/C1),2)-pow(log(C2),2)-3.0/2.0*log(C2)));
    b2 /= 2.0;
    BVec[1] = b2;
}

void Process::UniversalSud(int type, int nf){
    double A1, A2, A3;
    if(AVec.size() == 0) AVec.resize(A);
    if(BVec.size() == 0) BVec.resize(B);
    if(type == 0) {
        if(A>0){
            A1 = CF;
            AVec[0] = CF;
        }
        if(A>1){
            A2 = 0.5*CF*((67.0/18.0-pi2/6.0)*CA-10.0/9.0*TR-4.0*beta1*log(B0/C1));
            AVec[1] = A2;
        }
        if(A>2){
            A3 = CF*CF*nf*0.5*(ZETA3-55.0/48.0)-CF*nf*nf/108.0+CA*CA*CF*(11.0*ZETA3/24.0+11*pi2*pi2/720.0-67.0*pi2/216.0+245.0/96.0)
               + CA*CF*nf*(-7.0*ZETA3/12.0+5.0*pi2/108.0-209.0/432.0);
            A3 += -2*A2*2*beta1*log(B0/C1)-pow(2*beta1,2)*A1*pow(log(B0/C1),2)-A1/2.0*beta2*log(B0/C1);
            AVec[2] = A3;
        }
        if(A>3){
            error(" Invalid order for A coefficient", sudError);
        }
        if(B>0){
            BVec[0] = CF*(-3.0/2.0-2.0*log(C2*B0/C1));
        }
    } else if(type == 1) {
        if(A>0){
            A1 = CA;
            AVec[0] = CA;
        }
        if(A>1){
            A2 = 0.5*CF*((67.0/18.0-pi2/6.0)*CA-10.0/9.0*TR-4.0*beta1*log(B0/C1));
            A2 = A2*CA/CF-A1*2*beta1*log(B0/C1);
            AVec[1] = A2;
        }
        if(A>2){
            A3 = CF*CF*nf*0.5*(ZETA3-55.0/48.0)-CF*nf*nf/108.0+CA*CA*CF*(11.0*ZETA3/24.0+11*pi2*pi2/720.0-67.0*pi2/216.0+245.0/96.0)
               + CA*CF*nf*(-7.0*ZETA3/12.0+5.0*pi2/108.0-209.0/432.0);
            A3 = A3*CA/CF-2*A2*2*beta1*log(B0/C1)-pow(2*beta1,2)*A1*pow(log(B0/C1),2)-A1/2.0*beta2*log(B0/C1);
            AVec[2] = A3;
        }
        if(A>3){
            error(" Invalid order for A coefficient", sudError);
        }
        if(B>0){
            BVec[0] = -2*beta1;
        }
    }
}

void Process::SetC1C4() {
    switch(iCFlags){
        case 1:
            C2 = 1;
            C1 = C2*B0;
            C3 = B0;
            C4 = C2;
            break;
        case 2:
            C2 = 0.5;
            C1 = C2*B0;
            C3 = B0;
            C4 = C2;
            break;
        case 3:
            C2 = 0.25;
            C1 = C2*B0;
            C3 = B0;
            C4 = C2;
            break;
        case 4:
            C2 = 2.0;
            C1 = C2*B0;
            C3 = B0;
            C4 = C2;
            break;
        case 5:
            C2 = 1.0;
            C1 = 0.5;
            C3 = B0;
            C4 = C2;
            break;
        default:
            error(" Invalid iCFlag", cflagError);
    }
}

void Process::CalcXSect() {
    switch(LTO){
        //Leading Order
        case -1: 
            LO();
            break;
        // Resummation
        case 0:
            Resum();
            break;
        // DelSig
        case 1:
            DelSig();
            break ;
        // Asymptotic
        case 2:
            Asym();
            break;
        // Y
        case 3:
            Pert(); 
            break;
    }

}

double Process::YMaximum(double q, double qT) {
    double t1 = ECM*ECM;
    double t2 = sqrt(qT*qT+q*q);
    double t3 = 2*ECM*t2;

    return acosh(t1/t3);
}

