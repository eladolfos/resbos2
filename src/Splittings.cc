#include "Process.hh"
#include "HoppetInterface.hh"
//#include "Chaplin.hh"
#include "Utility.hh"
#include <mutex>

#define pi M_PI
#define pi2 pi*pi
#define NC 3.0
#define CA NC
#define CF (NC*NC-1)/(2*NC)
#define EULER 0.577215664901
#define ZETA3 1.2020569032
#define ZETA5 1.0369277551
#define B0 2.0*exp(-EULER)


std::mutex hoppetMutex;

double Process::P1ConvF(int pid, double x, double muF) {
//    std::lock_guard<std::mutex> lock(hoppetMutex);
    std::map<int, double> results = GetConvolution(muF, x, 0, 0, 1);
    return results[pid]/x;
}

double Process::P2ConvF(int pid, double x, double muF) {
//    std::lock_guard<std::mutex> lock(hoppetMutex);
    std::map<int, double> results = GetConvolution(muF, x, 0, 0, 2);
    return results[pid]/x;
}

double Process::P3ConvF(int pid, double x, double muF) {
//    std::lock_guard<std::mutex> lock(hoppetMutex);
    std::map<int, double> results = GetConvolution(muF, x, 0, 0, 3);
    return results[pid]/x;
}

double Process::P1P1ConvF(int pid, double x, double muF) {
//    std::lock_guard<std::mutex> lock(hoppetMutex);
    std::map<int, double> results = GetConvolution(muF, x, 0, 1, 1);
    return results[pid]/x;
}

double Process::P1P2ConvF(int pid, double x, double muF) {
//    std::lock_guard<std::mutex> lock(hoppetMutex);
    std::map<int, double> results = GetConvolution(muF, x, 0, 1, 2);
    return results[pid]/x;
}

double Process::P2P1ConvF(int pid, double x, double muF) {
//    std::lock_guard<std::mutex> lock(hoppetMutex);
    std::map<int, double> results = GetConvolution(muF, x, 0, 2, 1);
    return results[pid]/x;
}

double Process::P1P1P1ConvF(int pid, double x, double muF) {
//    std::lock_guard<std::mutex> lock(hoppetMutex);
    std::map<int, double> results = GetConvolution(muF, x, 1, 1, 1);
    return results[pid]/x;
}

double Process::C1ConvF(int pid, double x, double muF) {
    double uplim = 1.0;
    double dnlim = x;

    auto boundCxFqq = std::function<double(double)>(std::bind(&Process::C1xFqq,this,pid,x,muF,std::placeholders::_1));
    Integrate CxFqqInt(boundCxFqq);
    double cqq = CxFqqInt.AdaptiveIntegrate(dnlim, uplim,1E-16,1E-8,0);

    auto boundCxFqg = std::function<double(double)>(std::bind(&Process::C1xFqg,this,pid,x,muF,std::placeholders::_1));
    Integrate CxFqgInt(boundCxFqg);
    double cqg = CxFqgInt.AdaptiveIntegrate(dnlim, uplim,1E-16,1E-8,0);

    return cqq + cqg + pdf->Apdf(pid,x,muF)*0.5*H1();
}

double Process::C1xFqq(int pid, double x, double mu, double z) {
    double fpdf = pdf -> Apdf(pid,z,mu);
    double y = x/z;

    double t1=1.0/z;
    double t2=0.5*CF*(1-y);

    return t1*t2*fpdf;
}

double Process::C1xFqg(int pid, double x, double mu, double z) {
    double fpdf = pdf -> Apdf(0,z,mu);
    double y = x/z;

    double t1=1.0/z;
    double t2=0.5*y*(1-y);

    return t1*t2*fpdf;
}

double Process::C2ConvF(int pid, double x, double muF) {
    double uplim = 1.0;
    double dnlim = x;

    auto boundC2xF = std::function<double(double)>(std::bind(&Process::C2xF,this,pid,x,muF,std::placeholders::_1));
    Integrate C2xF(boundC2xF);

    double c1 = C2xF.AdaptiveIntegrate(dnlim, uplim, 1E-16, 1E-8, 0);
}

double Process::C1P1ConvF(int pid, double x, double muF) {
    double uplim = 1.0;
    double dnlim = x;

    auto boundC1P1xF = std::function<double(double)>(std::bind(&Process::C1xP1xF,this,pid,x,muF,std::placeholders::_1));
    Integrate C1xP1xF(boundC1P1xF);
    
    double c1 = C1xP1xF.AdaptiveIntegrate(dnlim, uplim, 1E-16, 1E-8,0);
    double c2 = 0.5*H1()*P1ConvF(pid,x,muF);

    return c1+c2;
}

double Process::C1xP1xF(int pid, double x, double mu, double z) {
    double y =x/z;
    double fqIn = pdf -> Apdf(pid,y,mu), fg = pdf -> Apdf(0,y,mu);
    double CqqPqq, CqqPqg, CqgPgq, CqgPgg;
    int nf = pdf -> NFL(mu);
    double beta0 = (11*CA-2*nf)/6.0;

    CqqPqq = 0.5*CF*CF*(1-z)*(2*log(1-z)-log(z)-0.5)*fqIn/z;
    CqqPqg = 0.5*CF*(-1+0.5*z+0.5*z*z-(z+0.5)*log(z))*fg/z;
    CqgPgq = 0;
    double fall = 0;
    for(int i = -5; i <= 5; i++) {
        if(i==0) continue;
        double fpdf = pdf -> Apdf(i,y,mu);
        fall += fpdf;
        CqgPgq += 0.5*CF*(1.0/(3.0*z)-1+2*z*z/3-z*log(z))*fpdf/z;
    }
    CqgPgg = (CA*(z*(1-z)*log(1-z)-2*z*log(z)+1.0/(6.0*z)-0.5-5.0*z/2.0+17.0*z*z/6.0)+0.5*beta0*z*(1-z))*fg/z;

    return CqqPqq+CqqPqg+CqgPgq+CqgPgg;
}

double Process::C1P1P1ConvF(int pid, double x, double muF) {
    double uplim = 1.0;
    double dnlim = x;

    auto boundC1P1P1xF = std::function<double(double)>(std::bind(&Process::C1xP1xP1xF,this,pid,x,muF,std::placeholders::_1));
    Integrate C1xP1xP1xF(boundC1P1P1xF);

    double c1 = C1xP1xP1xF.AdaptiveIntegrate(dnlim, uplim, 1E-16, 1E-8, 0); 

    return c1;
}

double Process::C1xP1xP1xF(int pid, double x, double mu, double z) {
    double y = x/z;
    double fqIn = pdf -> Apdf(pid,y,mu), fg = pdf -> Apdf(0,y,mu);
    int nf = pdf -> NFL(mu);
    double beta0 = (11*CA-2*nf)/12.0;
    double CqqPqqPqq, CqqPqqPqg, CqqPqgPgq, CqqPqgPgg, CqgPgqPqq, CqgPgqPqg, CqgPggPgq, CqgPggPgg;

    CqqPqqPqq = fqIn/z;
    CqqPqqPqg = fg/z;
    CqqPqgPgg = fg/z;
    CqgPgqPqg = CF*(17*y*y/9.0+(-2.0*y*y/3.0-y/2+0.5)*log(y)-3*y+1.0/(9*y)-y*pow(log(y),2)/2+1)*fg/z;
    CqgPggPgg = (pow(beta0,2)*y*(1-y)+beta0*CA*(34*y*y/3.0+4*y*(1-y)*log(1-y)-10*y+2/(3*y)
              - 8*y*log(y)-2)+CA*CA*(4*y*(5-y)*xLi(2,y)-47*y*y+4*y*(1-y)*pow(log(1-y),2)
              + (-4*y*y+24*y-2/(3*y)-2)*log(y)+log(1-y)*(68*y*y/3.0+4*y*(1-y)*log(y)-20*y+4/(3*y)-4)
              - 8*pi2*y/3.0+149*y/3.0-3/y+8*y*pow(log(y),2)+1.0/3.0))*fg/z;

    CqqPqgPgq = 0;
    CqgPgqPqq = 0;
    CqgPggPgq = 0;
    double fall = 0;
    for(int i = -5; i <= 5; i++) {
        if(i==0) continue;
        double fpdf = pdf -> Apdf(i,y,mu);
        fall += fpdf;
        CqqPqgPgq += fpdf/z;
        CqgPgqPqq += CF*CF*(2*y*xLi(2,y)+(-4*y*y/3-y/2+1)*log(y)+(4*y*y/3+2/(3*y)-2)*log(1-y)
                   - pi2*y/3-7*y/6+y*pow(log(y),2)/2+7.0/6.0)*fpdf/z;
        CqgPggPgq += CF*(beta0*(2*y*y/3+1/(3*y)-y*log(y)-1)+CA*(2*y*xLi(2,y)-47*y*y/9
                   + (4*y*y/3+2/(3*y)-2)*log(1-y)-pi2*y/3+47*y/6-41/(18*y)+2*y*pow(log(y),2)
                   + (y-2/(3*y)-2)*log(y)-1.0/3.0))*fpdf/z;
    }

    return CqqPqqPqq+CqqPqqPqg+CqqPqgPgg+CqgPgqPqg+CqgPggPgg+CqqPqgPgq+CqgPgqPqq+CqgPggPgq;
}

double Process::C2P1ConvF(int pid, double x, double muF) {
    double uplim = 1.0;
    double dnlim = x;

    auto boundC2P1xF = std::function<double(double)>(std::bind(&Process::C2xP1xF,this,pid,x,muF,std::placeholders::_1));
    Integrate C2xP1xF(boundC2P1xF);

    double c1 = C2xP1xF.AdaptiveIntegrate(dnlim, uplim, 1E-16, 1E-8, 0);

    return c1;
}

double Process::C2xP1xF(int pid, double x, double muF, double z) {
//    double y = x/z, y2 = y*y;
//    double fqIn = pdf -> Apdf(pid,y,mu), fg = pdf -> Apdf(0,y,mu);
//    int nf = pdf -> NFL(mu);
//    double beta0 = (11*CA-2*nf)/12.0;
//
//    double lnY = log(y), lnY2 = pow(log(y),2), lnY3 = lnY*lnY2,
//           lnY4 = lnY2*lnY2;
//
//    double C2qqbPqgLnYTerms = (-y2+y-1)/216*lnY4+((2*y2-7*y+2*(2*y2+2*y+1)*log(1+y))/216.0-5.0/432.0)*lnY3+
//        (-1.0/18.0*xLi(2,-y)*y2-89*y2/216.0-11*y/48.0+(2*y2+2*y+1)/18.0*log(1-y)*log(1-y)
//        +(-2*y2-2*y-1)/36.0*log(1+y)*log(1+y)+(3*y2+5*y+2)/36.0*log(1+y)-1.0/12.0)*lnY2
//        +((2*y2+2*y+1)/54.0*pow(log(1-y),3)+(-2*y2-2*y-1)/18*log(2)*pow(log(1-y),2)+
//        (-pi2*y2/54-59*y2/108-pi2*y/54+y/18+(2*y2+2*y+1)/9*xLi(2,1-y)-(2*y2+2*y+1)/9*xLi(2,-y)
//        +(2*y2+2*y+1)/9*xLi(2,y)+(2*y2+2*y+1)/18*log(2)*log(2)-pi2/108+5.0/12.0+2/(27.0*y))*log(1-y)
//        +(2*y2+2*y+1)/27*pow(log(1+y),3)-pi2*y2/108+203*y2/162+(-y2/6-5*y/18+(y2+2*y+1)/9*log(-y)-(2*y2+2*y+1)/18*log(2)-1.0/9.0)*pow(log(1+y),2)-5*pi2*y/108+127*y/108+(-y2/6-7*y/18+1.0/18.0)*xLi(2,-x)
//        -(4*y2-11*y-5)/18*xLi(2,x)+log(1+y)*(-pi2*y2/54+4*y2/9-pi2*y/54+y/2+(2*y2+2*y+1)/9*xLi(2,-x)
//        +(2*y2+4*y+2)/9*xLi(2,1+y)+(2*y2+2*y+1)/18*log(2)*log(2)-pi2/108+1.0/18.0)
//        +(2*y2+2*y+1)/9*xLi(3,(1-y)/2)-(2*y2+2*y+1)/9*xLi(3,1-y)+(2*y2+2*y+1)/18*xLi(3,-y)
//        -(4*y2+2*y+1)/18*xLi(3,y)-(2*y2+2*y+1)/9*xLi(3,2*y/(1-y))+(2*y2+2*y+1)/9*xLi(3,y/(1+y))
//        +(2*y2+2*y+1)*(-xLi(3,2*y/(1+y))+xLi(3,(1+y)/2))-(2*y2+4*y+2)/9*xLi(3,1+y)+(y2+2*y+1)/6*ZETA3
//        -(2*y2+2*y+1)*pow(log(2),3)+pi2*(2*y2+2*y+1)/54*log(2)-pi2/24+209.0/432.0)*log(y);
//
//    double C2qqbPqgRest = (4*y2+4*y+2)/27*log(-y)*pow(log(1+y),3)+23*pi2*pi2*y2/3240
//        +83*pi2*y2/648-10565*y2/7776+(-2*y-1)/18*pow(xLi(2,-x),2)+11*pi2*pi2*y/1620
//        +7*pi2*y/216-y/54-(2*y2+2*y+1)/9*HPL4real(0,1,0,-1,y,0)
//        +(pi2*y2/27+4*y2/9+pi2*y/54+y/2+pi2/108+1.0/18.0)*xLi(2,-y)
//        +(-59*y2/108+y/18-(2*y2+2*y+1)/9*xLi(2,-x)+5.0/12.0+2/(27*y))*xLi(2,y)
//        +pow(log(1+y),2)*(pi2*y2/54+pi2*y/54-(3*y2+5*y+2)/18*log(-y));

    double y = x/z;
    double P1xFin = P1ConvF(pid,x,muF), P1xFg = P1ConvF(0,x,muF);
}
