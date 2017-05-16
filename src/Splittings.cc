#include "Process.hh"
#include "HoppetInterface.hh"
#include "SingularTerms.hh"
//#include "Chaplin.hh"
#include "Utility.hh"
#include <mutex>
#include <future>
#include <condition_variable>
#include <mutex>

#define pi M_PI
#define pi2 pi*pi
#define NC 3.0
#define CA NC
#define CF (NC*NC-1)/(2*NC)
#define EULER 0.577215664901
#define ZETA3 1.2020569031595942854
#define ZETA5 1.0369277551433699263
#define B0 2.0*exp(-EULER)

//std::mutex hoppetMutex;

double Process::P1ConvF(int pid, double x, double muF, Hoppet *h) {
    //std::lock_guard<std::mutex> lock(hoppetMutex);
    std::map<int, double> results = h -> GetConvolution(muF, x, 0, 0, 1);
    return results[pid]/x;
}

double Process::P2ConvF(int pid, double x, double muF, Hoppet *h) {
    //std::lock_guard<std::mutex> lock(hoppetMutex);
    std::map<int, double> results = h -> GetConvolution(muF, x, 0, 0, 2);
    return results[pid]/x;
}

double Process::P3ConvF(int pid, double x, double muF, Hoppet *h) {
    //std::lock_guard<std::mutex> lock(hoppetMutex);
    std::map<int, double> results = h -> GetConvolution(muF, x, 0, 0, 3);
    return results[pid]/x;
}

double Process::P1P1ConvF(int pid, double x, double muF, Hoppet *h) {
    //std::lock_guard<std::mutex> lock(hoppetMutex);
    std::map<int, double> results = h -> GetConvolution(muF, x, 0, 1, 1);
    return results[pid]/x;
}

double Process::P1P2ConvF(int pid, double x, double muF, Hoppet *h) {
    //std::lock_guard<std::mutex> lock(hoppetMutex);
    std::map<int, double> results = h -> GetConvolution(muF, x, 0, 1, 2);
    return results[pid]/x;
}

double Process::P2P1ConvF(int pid, double x, double muF, Hoppet *h) {
    //std::lock_guard<std::mutex> lock(hoppetMutex);
    std::map<int, double> results = h -> GetConvolution(muF, x, 0, 2, 1);
    return results[pid]/x;
}

double Process::P1P1P1ConvF(int pid, double x, double muF, Hoppet *h) {
    //std::lock_guard<std::mutex> lock(hoppetMutex);
    std::map<int, double> results = h -> GetConvolution(muF, x, 1, 1, 1);
    return results[pid]/x;
}

double Process::C1ConvF(int pid, double x, double muF) {
    double uplim = 1.0;
    double dnlim = x;

    auto boundCxFqq = std::function<double(double)>(std::bind(&Process::C1xFqq,this,pid,x,muF,std::placeholders::_1));
    Integrate CxFqqInt(boundCxFqq);
    double cqq = CxFqqInt.AdaptiveIntegrate(dnlim, uplim,1E-8,1E-4,0);

    auto boundCxFqg = std::function<double(double)>(std::bind(&Process::C1xFqg,this,pid,x,muF,std::placeholders::_1));
    Integrate CxFqgInt(boundCxFqg);
    double cqg = CxFqgInt.AdaptiveIntegrate(dnlim, uplim,1E-8,1E-4,0);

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

double Process::GetC2ConvF(int pid, double x, double muF) {
    if(pid < 0) return c2xfGrid[std::abs(pid)+5] -> Interpolate(x,muF)/x;
    else return c2xfGrid[pid] -> Interpolate(x,muF)/x;
}

double Process::C2ConvF(int pid, double x, double muF, PDF *pdf) {
    double fpdf = pdf -> Apdf(pid,x,muF);
    int nf = pdf -> NFL(muF);
    double uplim = 1.0;
    double dnlim = x;

    auto boundC2xF = std::function<double(double)>(std::bind(&Process::C2xF,this,pid,x,muF,std::placeholders::_1,pdf));
    Integrate C2xF(boundC2xF);
    double c1 = C2xF.AdaptiveIntegrate(dnlim, uplim, 1E-8, 1E-4, 0);
    double c2 = 0, c3 = 0, c4 = 0;
    if(scheme == "CSS" || mode == "FO" || mode == "Asym") {
        c1 += 0.5*(H2(nf)-0.25*pow(H1(),2))*fpdf; 
    }
    auto boundSxF = std::function<double(double)>(std::bind(&Process::SxF,this,pid,x,muF,std::placeholders::_1,pdf));
    Integrate SxFInt(boundSxF);
    c1 += 0.5*((7.0*ZETA3/2.0-101.0/27.0)*CA*CF+14.0/27.0*CF*nf)*(SxFInt.AdaptiveIntegrate(dnlim, uplim,1E-8,1E-4,0)/pow(pdf->Alpi(muF),2)+log(1-x)*fpdf);
    return c1+c2+c3;
}

void Process::InitC2xFGrid() {
    // Initialize the Grid2D objects
    std::vector<double> xVec, qVec;
    for(int i = 0; i < nX; i++) {
        double A = 3.0;
        double xMin = 1E-8;
        double zMin = pow(xMin,1/A);
        double dz = (1-zMin)/nX;
        double z = zMin + i*dz;
        xVec.push_back(pow(z,A));
    }
    for(int j = 0; j < nB; j++) {
        double dtt = 1.5/(double)nB;
        double qBase = 0.1;
        double tt = 1.0+j*dtt;
        qVec.push_back(qBase*exp(exp(tt)));
    }
    c2xfGrid.resize(11);
    for(int i = 1; i < 6; i++) {
        c2xfGrid[i] = new Grid2D(nX,nB);
        c2xfGrid[i] -> InitGrid(xVec,qVec);
        c2xfGrid[i+5] = new Grid2D(nX,nB);
        c2xfGrid[i+5] -> InitGrid(xVec,qVec);
    }

    // Generate grids
    std::vector<std::future<void>> futures;
    progress = 0;
    for(int k = 1; k <= 5; k++) {
        for(int iX = 0; iX < nX; iX++) {
            futures.emplace_back(
                    pool->enqueue([this, k, iX] {
                        ParallelC2xFGrid(k, iX, c2xfGrid[k], c2xfGrid[k+5], pdfThreaded[std::this_thread::get_id()]);
                    })
            );
        }
    }

    // WaitAll: wait and process futures in the order they complete
    size_t cur = 0;
    size_t running = futures.size();

    while(running > 1) { //poll vector of futures for one that is ready
        std::future<void> &f = futures[cur];

        auto status = f.wait_for(std::chrono::milliseconds(10));
        if(status == std::future_status::ready) {
            f.get();

            running--;
            futures.erase(futures.begin() + cur);
        }

        cur++; if(cur >= running) cur = 0;
        ProgressBar((double)progress/(double)(5*(nX-1)*nB));
    }

    futures[0].get(); //must wait for the last one
    ProgressBar(1);
    std::cout << std::endl << std::setprecision(6) << std::scientific;

    double x = 0.01, b = 0.03733056573857667;
    double bs = bStar(b);
    double mu = C3/bs;
    std::cout << C3 << "\t" << B0 << "\t" << 1.0/B0 << "\t" <<  mu << "\t" << pdf->Alpi(mu) << std::endl;
    int nf = pdf -> NFL(mu);
    std::cout << scheme << std::endl;
    for(int i = 1; i < 6; i++) {
        std::cout << i << "\t" << c2xfGrid[i] -> Interpolate(x,mu)/x << "\t" << C2ConvF(i,x,mu,pdf) << std::endl;
        std::cout << -i << "\t" << c2xfGrid[i+5] -> Interpolate(x,mu)/x << "\t" << C2ConvF(-i,x,mu,pdf) << std::endl;
    }
    x = 0.000083;
    b = 0.4;
    bs = bStar(b);
    mu = C3/bs;
    nf = pdf -> NFL(mu);
    std::cout << mu << "\t" << mb << std::endl;
    for(int i = 1; i <= nf; i++) {
        std::cout << i << "\t" << c2xfGrid[i] -> Interpolate(x,mu)/x << "\t" << C2ConvF(i,x,mu,pdf) << std::endl;
        std::cout << -i << "\t" << c2xfGrid[i+5] -> Interpolate(x,mu)/x << "\t" << C2ConvF(-i,x,mu,pdf) << std::endl;
    }
    x = 0.675128;
    for(int i = 1; i <= nf; i++) {
        std::cout << i << "\t" << c2xfGrid[i] -> Interpolate(x,mu)/x << "\t" << C2ConvF(i,x,mu,pdf) << std::endl;
        std::cout << -i << "\t" << c2xfGrid[i+5] -> Interpolate(x,mu)/x << "\t" << C2ConvF(-i,x,mu,pdf) << std::endl;
    }
}

void Process::ParallelC2xFGrid(int k, int iX, Grid2D* cxfPlus, Grid2D* cxfMinus, PDF *pdf){
    double x = cxfPlus -> GetX(iX);
    for(int j = 0; j < nB; j++) {
        double amu = cxfPlus -> GetY(j);
        int nfEff = pdf -> NFL(amu); 
    
        if(fabs(k)>nfEff) {
            cxfPlus -> AddPoint(x,amu,0);
            cxfMinus -> AddPoint(x,amu,0);
            progress++;
            continue;
        }
        double conv = C2ConvF(k,x,amu, pdf);
        cxfPlus->AddPoint(x,amu,conv*x);
        if(k!=0){
            if(k==1||k==2) cxfMinus->AddPoint(x,amu,C2ConvF(-k,x,amu,pdf)*x);
            else cxfMinus -> AddPoint(x,amu,conv*x);
        }
        progress++;
    }
}

double Process::C2xF(int pid, double x, double muF, double z, PDF *pdf) {
    double fpdf = pdf -> Apdf(pid,z,muF);
    double alpi = pdf -> Alphas(muF)/pi;
    double y = x/z;
    int nfEff = pdf -> NFL(muF);

    double t1=1.0/z;
    double t2=0;
    t2 = CA*CF*((1.0+y*y)/(1-y)*(-xLi(3,1-y)/2.0+xLi(3,y)-xLi(2,y)*log(y)/2.0-0.5*xLi(2,y)*log(1-y)-1.0/24.0*pow(log(y),3)-0.5*pow(log(1-y),2)*log(y)
       +1.0/12.0*pi2*log(1-y)-pi2/8)+1.0/(1.0-y)*(-0.25*(11-3*y*y)*ZETA3-1.0/48.0*(-y*y+12*y+11)*pow(log(y),2)-1.0/36.0*(83.0*y*y-36.0*y+29.0)*log(y)+pi2*y/4.0)
       +(1-y)*(xLi(2,y)/2+0.5*log(1-y)*log(y))+(y+100)/27.0+0.25*y*log(1-y));
    t2 += CF*nfEff*((1.0+y*y)/(72.0*(1.0-y))*log(y)*(3.0*log(y)+10.0)+(-19.0*y-37.0)/108.0);
    t2 += CF*CF*((1.0+y*y)/(1.0-y)*(xLi(3,1-y)/2.0+xLi(2,y)*log(1.0-y)/2.0+3.0*xLi(2,y)*log(y)/2.0+3.0/4.0*log(y)*pow(log(1.0-y),2)+pow(log(y),2)*log(1-y)/4.0
                -1.0/12.0*pi2*log(1-y))
            +(1-y)*(-xLi(2,y)-1.5*log(1-y)*log(y)+2.0*pi2/3.0-29.0/4.0)+1.0/24.0*(1+y)*pow(log(y),3)
            +1.0/(1.0-y)*(1.0/8.0*(-2*y*y+2*y+3)*pow(log(y),2)+0.25*(17*y*y-13*y+4)*log(y))-y/4.0*log(1-y));
//    if(y < 0.9) {
        t2 += CF*CF*((1.0+y*y)/(1.0-y)*(5*(ZETA3-xLi(3,y))/2.0));
//    } else {
//        t2 += CF*CF*SingularTerms(y);
//    }
    t2 -= CF*CF/4.0*((2*pi2-18)*(1-y)-(1+y)*log(y));
    t2 += CF*(1/y*(1-y)*(2*y*y-y+2)*(xLi(2,y)/6+1.0/6.0*log(1-y)*log(y)-pi2/36)+1/(216*y)*(1-y)*(136*y*y-143*y+172)-1.0/48.0*(8*y*y+3*y+3)*pow(log(y),2)
            +1.0/36.0*(32*y*y-30*y+21)*log(y)+1.0/24.0*(1+y)*pow(log(y),3));
    t2 /= 2.0;
    if(scheme == "CSS" || mode == "FO" || mode == "Asym") {
        t2 += 0.25*CF*(1-y)*H1();
    }

    double CxFQQ = t1*t2*fpdf;

    fpdf = pdf -> Apdf(0,z,muF);

    t2 = CA*(-1/(12*y)*(1-y)*(11*y*y-y+2)*xLi(2,1-y)+(2*y*y-2*y+1)*(xLi(3,1-y)/8-xLi(2,1-y)*log(1-y)/8+pow(log(1-y),3)/48)
            + (2*y*y+2*y+1)*(3*xLi(3,-y)/8+xLi(3,1/(1+y))/4.0-xLi(2,-y)*log(y)/8-pow(log(1+y),3)/24+pow(log(y),2)*log(1+y)/16.0+pi2/48*log(1+y))
            +0.25*y*(1+y)*xLi(2,-y)+y*xLi(3,y)-0.5*y*xLi(2,1-y)*log(y)-y*xLi(2,y)*log(y)-3.0/8.0*(2*y*y+1)*ZETA3-149*y*y/216.0-(44*y*y-12*y+3)/96*pow(log(y),2)
            +(68*y*y+6*pi2*y-30*y+21)/72.0*log(y)+pi2*y/24.0+43*y/48.0+43/(108*y)+(2*y+1)/48.0*pow(log(y),3)-0.5*y*log(1-y)*pow(log(y),2)-(1-y)/8.0*y*pow(log(1-y),2)
            +0.25*y*(1+y)*log(1+y)*log(y)+(3-4*y)/16.0*y*log(1-y)-35.0/48.0);
    t2 += CF*((2*y*y-2*y+1)*(ZETA3-xLi(3,1-y)/8.0-xLi(3,y)/8.0+xLi(2,1-y)*log(1-y)/8.0+xLi(2,y)*log(y)/8.0-pow(log(1-y),3)/48.0
                +log(y)*pow(log(1-y),2)/16.0+pow(log(y),2)*log(1-y)/16.0)-3*y*y/8.0-(4*y*y-2*y+1)/96.0*pow(log(y),3)+(-8*y*y+12*y+1)/64.0*pow(log(y),2)
            +(-8*y*y+23*y+8)/32.0*log(y)+5*pi2/24.0*(1-y)*y+11*y/32.0+(1-y)*y/8.0*pow(log(1-y),2)-0.25*(1-y)*y*log(1-y)*log(y)-(3-4*y)*y/16.0*log(1-y)-9.0/32.0);
    t2 -= CF/4.0*(y*log(y)+0.5*(1-y*y)+(pi2-8)*y*(1-y));
    if(scheme == "CSS" || mode == "FO" || mode == "Asym") {
        t2 += 0.25*y*(1-y)*H1();
    }
    double CxFQG = t1*t2*fpdf;

    double CxFGG = 0;
    t2=-0.5*y*(1-y+0.5*(1+y)*log(y));
    CxFGG = t1*t2*fpdf;

    double CxFQQB = 0;
    fpdf = pdf -> Apdf(-pid,z,muF);
    t2=CF*(CF-0.5*CA)*((1+y*y)/(1+y)*(3*xLi(3,-y)/2.0+xLi(3,y)+xLi(3,1/(1+y))-xLi(2,-y)*log(y)/2.0-xLi(2,y)*log(y)/2.0-pow(log(y),3)/24.0-pow(log(1+y),3)/6.0
                +0.25*log(1+y)*pow(log(y),2)+pi2/12.0*log(1+y)-3*ZETA3/4.0)+(1-y)*(xLi(2,y)/2.0+0.5*log(1-y)*log(y)+15.0/8.0)
            -0.5*(1+y)*(xLi(2,-y)+log(y)*log(1+y))+pi2/24.0*(y-3)+(11*y+3)/8.0*log(y));
    t2+=CF*(1/(12*y)*(1-y)*(2*y*y-y+2)*(xLi(2,y)+log(1-y)*log(y)-pi2/6.0)+1/(432*y)*(1-y)*(136*y*y-143*y+172)-(8*y*y+3*y+3)/96.0*pow(log(y),2)
            +(32*y*y-30*y+21)/72.0*log(y)+(1+y)/48.0*pow(log(y),3));
    CxFQQB = t1*t2*fpdf;

    double CxFQQP = 0;
    fpdf = 0;
    for(int i = -5; i <= 5; i++){
        if(std::abs(i) == std::abs(pid) || i == 0) continue;
        fpdf += pdf -> Apdf(i,z,muF);
    }

    t2=CF*((1-y)/(12*y)*(2*y*y-y+2)*(xLi(2,y)+log(1-y)*log(y)-pi2/6)+(1-y)/(432*y)*(136*y*y-143*y+172)+(1+y)/48.0*pow(log(y),3)
            -(8*y*y+3*y+3)/96.0*pow(log(y),2)+(32*y*y-30*y+21)/72.0*log(y));

    CxFQQP = t1*t2*fpdf;

    return CxFQQ + CxFQG + CxFGG + CxFQQB + CxFQQP; 

}

double Process::C1P1ConvF(int pid, double x, double muF, Hoppet *h) {
    double uplim = 1.0;
    double dnlim = x;

    auto boundC1P1xF = std::function<double(double)>(std::bind(&Process::C1xP1xF,this,pid,x,muF,std::placeholders::_1));
    Integrate C1xP1xF(boundC1P1xF);

    double c1 = C1xP1xF.AdaptiveIntegrate(dnlim, uplim, 1E-8, 1E-4,0);
    double c2 = 0.5*H1()*P1ConvF(pid,x,muF,h);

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

double Process::P1C1ConvF(int pid, double x, double muF) {
    return 0;
}

double Process::P1xC1xF(int pid, double x, double mu, double z) {
    double y =x/z;
    double fqIn = pdf -> Apdf(pid,y,mu), fg = pdf -> Apdf(0,y,mu);
    double PqqCqq, PqqCqg, PqgCgq, PqgCgg;
    int nf = pdf -> NFL(mu);
    double beta0 = (11*CA-2*nf)/6.0;

    PqqCqq = 0.5*CF*CF*(1-z)*(2*log(1-z)-log(z)-0.5)*fqIn/z;
    PqqCqg = CF*((z-z*z)*log(1-z)+(z*z-0.5*z)*log(z)-z/4.0+0.25)*fg/z;
    double fall = 0;
//    for(int i = -5; i <= 5; i++) {
//        if(i==0) continue;
//        double fpdf = pdf -> Apdf(i,y,mu);
//        fall += fpdf;
//        PqgCgq = CF*(-z*z/3.0-0.25*z+1/(3*z)+(z/2.0+0.5)*log(z)+0.25)*fpdf/z;
//    }
//    PqgCgg = CA*(z*z/6.0-z/2.0+1/(3*z)+log(z)/2.0)*fg/z;

    PqgCgq = 0; PqgCgg = 0;
    return PqqCqq + PqqCqg + PqgCgq + PqgCgg;
}

double Process::C1P1P1ConvF(int pid, double x, double muF, Hoppet *h) {
    double uplim = 1.0;
    double dnlim = x;

    auto boundCxF = std::function<double(double)>(std::bind(&Process::C1xP1xP1xF,this,pid,x,muF,std::placeholders::_1, h));
    Integrate CxFInt(boundCxF);
    double c1 = CxFInt.AdaptiveIntegrate(dnlim, uplim,1E-8,1E-4,0);

    return c1+ P1P1ConvF(pid,x,muF,h)*0.5*H1();
}

double Process::C1xP1xP1xF(int pid, double x, double mu, double z, Hoppet *h) {
    double fpdf = P1P1ConvF(pid,z,mu,h), fpdfg = P1P1ConvF(0,z,mu,h); 
    double y = x/z;

    double t1=1.0/z;
    double t2= 0.5*CF*(1-y);
    double C1P1P1qq = t1*t2*fpdf;

    t2=0.5*y*(1-y);

    return t1*t2*fpdfg+C1P1P1qq;
}

double Process::C2P1ConvF(int pid, double x, double muF, Hoppet *h) {
    double fpdf = P1ConvF(pid,x,muF,h);
    int nf = pdf -> NFL(muF);
    double uplim = 1.0;
    double dnlim = x;

    auto boundC2xF = std::function<double(double)>(std::bind(&Process::C2xP1xF,this,pid,x,muF,std::placeholders::_1,h));
    Integrate C2xF(boundC2xF);
    double c1 = C2xF.AdaptiveIntegrate(dnlim, uplim, 1E-8, 1E-4, 0);
    double c2 = 0, c3 = 0, c4 = 0;
    if(scheme == "CSS" || mode == "FO" || mode == "Asym") {
        c1 += 0.5*(H2(nf)-0.25*pow(H1(),2))*fpdf; 
    }
    auto boundSxF = std::function<double(double)>(std::bind(&Process::SxFC2P1,this,pid,x,muF,std::placeholders::_1,h));
    Integrate SxFInt(boundSxF);
    c1 += 0.5*((7.0*ZETA3/2.0-101.0/27.0)*CA*CF+14.0/27.0*CF*nf)*(SxFInt.AdaptiveIntegrate(dnlim, uplim,1E-8,1E-4,0)/pow(pdf->Alpi(muF),2)+log(1-x)*fpdf);
    return c1+c2+c3;
}

double Process::SxFC2P1(int pid, double x, double mu, double z, Hoppet *h){
    double alpi = pdf -> Alphas(mu)/pi;
    double fpdf1 = P1ConvF(pid,x/z,mu,h), fpdf2 = P1ConvF(pid,x,mu,h);
    double t1 = fpdf1/z-fpdf2;
    double t2 = 1.0/(1.0-z);

    return t1*t2*pow(alpi,2);
}

double Process::C2xP1xF(int pid, double x, double muF, double z, Hoppet *h) {
    double fpdf = P1ConvF(pid,z,muF,h);
    double alpi = pdf -> Alphas(muF)/pi;
    double y = x/z;
    int nfEff = pdf -> NFL(muF);

    double t1=1.0/z;
    double t2=0;
    t2 = CA*CF*((1.0+y*y)/(1-y)*(-xLi(3,1-y)/2.0+xLi(3,y)-xLi(2,y)*log(y)/2.0-0.5*xLi(2,y)*log(1-y)-1.0/24.0*pow(log(y),3)-0.5*pow(log(1-y),2)*log(y)
       +1.0/12.0*pi2*log(1-y)-pi2/8)+1.0/(1.0-y)*(-0.25*(11-3*y*y)*ZETA3-1.0/48.0*(-y*y+12*y+11)*pow(log(y),2)-1.0/36.0*(83.0*y*y-36.0*y+29.0)*log(y)+pi2*y/4.0)
       +(1-y)*(xLi(2,y)/2+0.5*log(1-y)*log(y))+(y+100)/27.0+0.25*y*log(1-y));
    t2 += CF*nfEff*((1.0+y*y)/(72.0*(1.0-y))*log(y)*(3.0*log(y)+10.0)+(-19.0*y-37.0)/108.0);
    t2 += CF*CF*((1.0+y*y)/(1.0-y)*(xLi(3,1-y)/2.0+xLi(2,y)*log(1.0-y)/2.0+3.0*xLi(2,y)*log(y)/2.0+3.0/4.0*log(y)*pow(log(1.0-y),2)+pow(log(y),2)*log(1-y)/4.0
                -1.0/12.0*pi2*log(1-y))
            +(1-y)*(-xLi(2,y)-1.5*log(1-y)*log(y)+2.0*pi2/3.0-29.0/4.0)+1.0/24.0*(1+y)*pow(log(y),3)
            +1.0/(1.0-y)*(1.0/8.0*(-2*y*y+2*y+3)*pow(log(y),2)+0.25*(17*y*y-13*y+4)*log(y))-y/4.0*log(1-y));
//    if(y < 0.9) {
        t2 += CF*CF*((1.0+y*y)/(1.0-y)*(5*(ZETA3-xLi(3,y))/2.0));
//    } else {
//        t2 += CF*CF*SingularTerms(y);
//    }
    t2 -= CF*CF/4.0*((2*pi2-18)*(1-y)-(1+y)*log(y));
    t2 += CF*(1/y*(1-y)*(2*y*y-y+2)*(xLi(2,y)/6+1.0/6.0*log(1-y)*log(y)-pi2/36)+1/(216*y)*(1-y)*(136*y*y-143*y+172)-1.0/48.0*(8*y*y+3*y+3)*pow(log(y),2)
            +1.0/36.0*(32*y*y-30*y+21)*log(y)+1.0/24.0*(1+y)*pow(log(y),3));
    t2 /= 2.0;
    if(scheme == "CSS" || mode == "FO" || mode == "Asym") {
        t2 += 0.25*CF*(1-y)*H1();
    }

    double CxFQQ = t1*t2*fpdf;

    fpdf = P1ConvF(0,z,muF,h);

    t2 = CA*(-1/(12*y)*(1-y)*(11*y*y-y+2)*xLi(2,1-y)+(2*y*y-2*y+1)*(xLi(3,1-y)/8-xLi(2,1-y)*log(1-y)/8+pow(log(1-y),3)/48)
            + (2*y*y+2*y+1)*(3*xLi(3,-y)/8+xLi(3,1/(1+y))/4.0-xLi(2,-y)*log(y)/8-pow(log(1+y),3)/24+pow(log(y),2)*log(1+y)/16.0+pi2/48*log(1+y))
            +0.25*y*(1+y)*xLi(2,-y)+y*xLi(3,y)-0.5*y*xLi(2,1-y)*log(y)-y*xLi(2,y)*log(y)-3.0/8.0*(2*y*y+1)*ZETA3-149*y*y/216.0-(44*y*y-12*y+3)/96*pow(log(y),2)
            +(68*y*y+6*pi2*y-30*y+21)/72.0*log(y)+pi2*y/24.0+43*y/48.0+43/(108*y)+(2*y+1)/48.0*pow(log(y),3)-0.5*y*log(1-y)*pow(log(y),2)-(1-y)/8.0*y*pow(log(1-y),2)
            +0.25*y*(1+y)*log(1+y)*log(y)+(3-4*y)/16.0*y*log(1-y)-35.0/48.0);
    t2 += CF*((2*y*y-2*y+1)*(ZETA3-xLi(3,1-y)/8.0-xLi(3,y)/8.0+xLi(2,1-y)*log(1-y)/8.0+xLi(2,y)*log(y)/8.0-pow(log(1-y),3)/48.0
                +log(y)*pow(log(1-y),2)/16.0+pow(log(y),2)*log(1-y)/16.0)-3*y*y/8.0-(4*y*y-2*y+1)/96.0*pow(log(y),3)+(-8*y*y+12*y+1)/64.0*pow(log(y),2)
            +(-8*y*y+23*y+8)/32.0*log(y)+5*pi2/24.0*(1-y)*y+11*y/32.0+(1-y)*y/8.0*pow(log(1-y),2)-0.25*(1-y)*y*log(1-y)*log(y)-(3-4*y)*y/16.0*log(1-y)-9.0/32.0);
    t2 -= CF/4.0*(y*log(y)+0.5*(1-y*y)+(pi2-8)*y*(1-y));
    if(scheme == "CSS" || mode == "FO" || mode == "Asym") {
        t2 += 0.25*y*(1-y)*H1();
    }
    double CxFQG = t1*t2*fpdf;

    double CxFGG = 0;
    t2=-0.5*y*(1-y+0.5*(1+y)*log(y));
    CxFGG = t1*t2*fpdf;

    double CxFQQB = 0;
    fpdf = P1ConvF(-pid,z,muF,h);
    t2=CF*(CF-0.5*CA)*((1+y*y)/(1+y)*(3*xLi(3,-y)/2.0+xLi(3,y)+xLi(3,1/(1+y))-xLi(2,-y)*log(y)/2.0-xLi(2,y)*log(y)/2.0-pow(log(y),3)/24.0-pow(log(1+y),3)/6.0
                +0.25*log(1+y)*pow(log(y),2)+pi2/12.0*log(1+y)-3*ZETA3/4.0)+(1-y)*(xLi(2,y)/2.0+0.5*log(1-y)*log(y)+15.0/8.0)
            -0.5*(1+y)*(xLi(2,-y)+log(y)*log(1+y))+pi2/24.0*(y-3)+(11*y+3)/8.0*log(y));
    t2+=CF*(1/(12*y)*(1-y)*(2*y*y-y+2)*(xLi(2,y)+log(1-y)*log(y)-pi2/6.0)+1/(432*y)*(1-y)*(136*y*y-143*y+172)-(8*y*y+3*y+3)/96.0*pow(log(y),2)
            +(32*y*y-30*y+21)/72.0*log(y)+(1+y)/48.0*pow(log(y),3));
    CxFQQB = t1*t2*fpdf;

    double CxFQQP = 0;
    fpdf = 0;
    for(int i = -5; i <= 5; i++){
        if(std::abs(i) == std::abs(pid) || i == 0) continue;
        fpdf += P1ConvF(i,z,muF,h);
    }

    t2=CF*((1-y)/(12*y)*(2*y*y-y+2)*(xLi(2,y)+log(1-y)*log(y)-pi2/6)+(1-y)/(432*y)*(136*y*y-143*y+172)+(1+y)/48.0*pow(log(y),3)
            -(8*y*y+3*y+3)/96.0*pow(log(y),2)+(32*y*y-30*y+21)/72.0*log(y));

    CxFQQP = t1*t2*fpdf;

    return CxFQQ + CxFQG + CxFGG + CxFQQB + CxFQQP; 

}

double Process::C1P2ConvF(int pid, double x, double muF, Hoppet *h) {
    double uplim = 1.0;
    double dnlim = x;

    auto boundC1xP2xF = std::function<double(double)>(std::bind(&Process::C1xP2xF,this,pid,x,muF,std::placeholders::_1,h));
    Integrate IntC1xP2xF(boundC1xP2xF);

    return IntC1xP2xF.AdaptiveIntegrate(dnlim, uplim, 1E-8, 1E-4, 0)+0.5*P2ConvF(pid,x,muF,h)*H1();
}

double Process::C1xP2xF(int pid, double x, double muF, double z, Hoppet *h) {
    double fpdf = P2ConvF(pid,z,muF,h), fpdfg = P2ConvF(0,z,muF,h); 
    double y = x/z;

    double t1=1.0/z;
    double t2= 0.5*CF*(1-y);
    double C1P2qq = t1*t2*fpdf;

    t2=0.5*y*(1-y);

    return t1*t2*fpdfg+C1P2qq;
}

void Process::InitC2xP1xFGrid() {
    // Initialize the Grid2D objects
    std::vector<double> xVec, qVec;
    for(int i = 0; i < nX; i++) {
        double A = 3.0;
        double xMin = 1E-8;
        double zMin = pow(xMin,1/A);
        double dz = (1-zMin)/nX;
        double z = zMin + i*dz;
        xVec.push_back(pow(z,A));
    }
    for(int j = 0; j < nB; j++) {
        double dtt = 1.5/(double)nB;
        double qBase = 0.1;
        double tt = 1.0+j*dtt;
        qVec.push_back(qBase*exp(exp(tt)));
    }
    c2xP1xfGrid.resize(11);
    for(int i = 1; i < 6; i++) {
        c2xP1xfGrid[i] = new Grid2D(nX,nB);
        c2xP1xfGrid[i] -> InitGrid(xVec,qVec);
        c2xP1xfGrid[i+5] = new Grid2D(nX,nB);
        c2xP1xfGrid[i+5] -> InitGrid(xVec,qVec);
    }

    // Generate grids
    std::vector<std::future<void>> futures;
    progress = 0;
    for(int k = 1; k < 6; k++) {
        for(int iX = 0; iX < nX; iX++) {
            futures.emplace_back(
                    pool->enqueue([this, k, iX] {
                        ParallelC2xP1xFGrid(k, iX, c2xP1xfGrid[k], c2xP1xfGrid[k+5], hoppetThreaded[std::this_thread::get_id()]);
                    })
            );
        }
    }

    // WaitAll: wait and process futures in the order they complete
    size_t cur = 0;
    size_t running = futures.size();

    while(running > 1) { //poll vector of futures for one that is ready
        std::future<void> &f = futures[cur];

        auto status = f.wait_for(std::chrono::milliseconds(10));
        if(status == std::future_status::ready) {
            f.get();

            running--;
            futures.erase(futures.begin() + cur);
        }

        cur++; if(cur >= running) cur = 0;
        ProgressBar((double)progress/(double)(5*(nX-1)*nB));
    }

    futures[0].get(); //must wait for the last one
    ProgressBar(1);
    std::cout << std::endl << std::setprecision(6) << std::scientific;

    double x = 0.01, b = 0.03733056573857667;
    double bs = bStar(b);
    double mu = C3/bs;
    std::cout << C3 << "\t" << B0 << "\t" << 1.0/B0 << "\t" <<  mu << "\t" << pdf->Alpi(mu) << std::endl;
    int nf = pdf -> NFL(mu);
    for(int i = 1; i < 6; i++) {
        std::cout << i << "\t" << c2xP1xfGrid[i] -> Interpolate(x,mu) << "\t" << C2P1ConvF(i,x,mu,hoppet) << std::endl;
        std::cout << -i << "\t" << c2xP1xfGrid[i+5] -> Interpolate(x,mu) << "\t" << C2P1ConvF(-i,x,mu,hoppet) << std::endl;
    }
    x = 0.000083;
    b = 0.4;
    bs = bStar(b);
    mu = C3/bs;
    nf = pdf -> NFL(mu);
    std::cout << mu << "\t" << mb << std::endl;
    for(int i = 1; i <= nf; i++) {
        std::cout << i << "\t" << c2xP1xfGrid[i] -> Interpolate(x,mu) << "\t" << C2P1ConvF(i,x,mu,hoppet) << std::endl;
        std::cout << -i << "\t" << c2xP1xfGrid[i+5] -> Interpolate(x,mu) << "\t" << C2P1ConvF(-i,x,mu,hoppet) << std::endl;
    }
    x = 0.675128;
    for(int i = 1; i <= nf; i++) {
        std::cout << i << "\t" << c2xP1xfGrid[i] -> Interpolate(x,mu) << "\t" << C2P1ConvF(i,x,mu,hoppet) << std::endl;
        std::cout << -i << "\t" << c2xP1xfGrid[i+5] -> Interpolate(x,mu) << "\t" << C2P1ConvF(-i,x,mu,hoppet) << std::endl;
    }
}

void Process::ParallelC2xP1xFGrid(int k, int iX, Grid2D* cxfPlus, Grid2D* cxfMinus, Hoppet *h){
    double x = cxfPlus -> GetX(iX);
    for(int j = 0; j < nB; j++) {
        double amu = cxfPlus -> GetY(j);
        int nfEff = pdf -> NFL(amu); 
    
        if(fabs(k)>nfEff) {
            cxfPlus -> AddPoint(x,amu,0);
            cxfMinus -> AddPoint(x,amu,0);
            progress++;
            continue;
        }
        double conv = C2P1ConvF(k,x,amu,h);
        cxfPlus->AddPoint(x,amu,conv);
        if(k!=0){
            if(k==1||k==2) cxfMinus->AddPoint(x,amu,C2P1ConvF(-k,x,amu,h));
            else cxfMinus -> AddPoint(x,amu,conv);
        }
        progress++;
    }
}

double Process::GetC2P1ConvF(int pid, double x, double muF) {
    if(pid < 0) return c2xP1xfGrid[std::abs(pid)+5] -> Interpolate(x,muF);
    return c2xP1xfGrid[pid] -> Interpolate(x,muF);
}

