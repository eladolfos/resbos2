#include "Process.hh"
#include "HoppetInterface.hh"
#include "Utility.hh"

#define pi M_PI
#define pi2 pi*pi
#define NC 3.0
#define CA NC
#define CF (NC*NC-1)/(2*NC)
#define EULER 0.577215664901
#define ZETA3 1.2020569032
#define ZETA5 1.0369277551
#define B0 2.0*exp(-EULER)

double Process::P1ConvF(int pid, double x, double muF) {
    std::map<int, double> results = GetConvolution(muF, x, 0, 0, 1);
    return results[pid]/x;
}

double Process::P2ConvF(int pid, double x, double muF) {
    std::map<int, double> results = GetConvolution(muF, x, 0, 0, 2);
    return results[pid]/x;
}

double Process::P3ConvF(int pid, double x, double muF) {
    std::map<int, double> results = GetConvolution(muF, x, 0, 0, 3);
    return results[pid]/x;
}

double Process::P1P1ConvF(int pid, double x, double muF) {
    std::map<int, double> results = GetConvolution(muF, x, 0, 1, 1);
    return results[pid]/x;
}

double Process::P1P2ConvF(int pid, double x, double muF) {
    std::map<int, double> results = GetConvolution(muF, x, 0, 1, 2);
    return results[pid]/x;
}

double Process::P2P1ConvF(int pid, double x, double muF) {
    std::map<int, double> results = GetConvolution(muF, x, 0, 2, 1);
    return results[pid]/x;
}

double Process::P1P1P1ConvF(int pid, double x, double muF) {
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

    return cqq + cqg + pdf->Apdf(pid,x,muF)*H1();
}

double Process::C1xFqq(int pid, double x, double mu, double z) {
    double fpdf = pdf -> Apdf(pid,z,mu);
    double y = x/z;

    double t1=1.0/z;
    double t2=0.5*CF*(1-y);

    return t1*t2*fpdf;
}

double Process::C1xFqg(int pid, double x, double mu, double z) {
    double fpdf = pdf -> Apdf(pid,z,mu);
    double y = x/z;

    double t1=1.0/z;
    double t2=0.5*y*(1-y);

    return t1*t2*fpdf;
}

double Process::C1P1ConvF(int pid, double x, double muF) {
    double uplim = 1.0;
    double dnlim = x;

    

}
