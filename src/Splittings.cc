#include "Process.hh"
#include "HoppetInterface.hh"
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

double Process::C2P1ConvF(int pid, double x, double mu) {
    double uplim = 1.0;
    double dnlim = x;

    auto boundC2P1xF = std::function<double(double)>(std::bind(&Process::C2xP1xF,this,pid,x,mu,std::placeholders::_1));
    Integrate C2xP1xF(boundC2P1xF);

    double c1 = C2xP1xF.AdaptiveIntegrate(dnlim, uplim, 1E-16, 1E-8, 0);
   
    return c1;
}

double Process::C2xP1xF(int pid, double x, double mu, double z) {
    double y = x/z;
    double P1xFin = P1ConvF(pid,y,mu);
    double C2qq, C2qg, C2gg, C2qqb, C2qqp;
}
