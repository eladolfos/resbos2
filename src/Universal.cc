#include "Process.hh"
#include "Utility.hh"
#include <iomanip>
#include <algorithm>
#include <functional>

#include <mutex>

#define pi M_PI
#define pi2 pi*pi
#define NC 3.0
#define CA NC
#define CF (NC*NC-1)/(2*NC)
#define EULER 0.577215664901
#define ZETA3 1.2020569032
#define ZETA5 1.0369277551
#define B0 (2.0*exp(-EULER))

std::mutex writeMutex;

void Process::ABSetup() {
    typedef PartType PT;
    std::map<std::string,double> ABCoefficients;
    A2Coeff.resize(3);
    A3Coeff.resize(3);
    B1Coeff.resize(3);
    B2Coeff.resize(3);
    B3Coeff.resize(3);
    A2c.resize(3);
    A3c.resize(3);
    B1c.resize(3);
    B2c.resize(3);
    B3c.resize(3);
    if(PType==PT::gg) 
        A1Coeff = CA;
    else if(PType==PT::qq)
        A1Coeff = CF;
    else if(PType==PT::qg)
        A1Coeff = 0.5*(CF+CA);

    for(int nf = 3; nf < 6; nf++) {
        double beta0 = (11*CA-2*nf)/12.0;
        double beta1 = (17*CA*CA-5*CA*nf-3*CF*nf)/6.0;
        double K = (67.0/18.0 - pi2/6.0)*CA-5.0/9.0*nf;
        double gamma;
        switch(PType){
            case PT::gg:
                // Canonical Values
                gamma = (-64.0/3.0-24*ZETA3)*CA*CA+16.0/3.0*CA*nf+4*CF*nf;
                A2c[nf-3] = 0.5*CA*K;
                A3c[nf-3] = CF*CF*nf*0.5*(ZETA3-55.0/48.0)-CF*nf*nf/108.0+CA*CA*CF*(11*ZETA3/24.0+11*pow(pi,4)/720.0-67.0*pi2/216+245/96.0)
                    +CA*CF*nf*(-7.0*ZETA3/12.0+5.0*pi2/108-209/432);
                B1c[nf-3] = -2*beta0;
                B2c[nf-3] = gamma/16.0+beta0*CA*pi2/6.0;

                break;
            case PT::qq:
                gamma = (-3+24*pi2/6.0-48*ZETA3)*CF*CF+(-17/3.0-88/3.0*pi2/6.0+24*ZETA3)*CF*CA+(2.0/3.0+16.0/3.0*pi2/6.0)*CF*nf;
                A2c[nf-3] = 0.5*CF*K;
                A3c[nf-3] = CF*CF*nf*0.5*(ZETA3-55.0/48.0)-CF*nf*nf/108.0+CA*CA*CF*(11*ZETA3/24.0+11*pow(pi,4)/720.0-67.0*pi2/216+245/96.0)
                    +CA*CF*nf*(-7.0*ZETA3/12.0+5.0*pi2/108.0-209.0/432.0);
                B1c[nf-3] = CF*(-3.0/2.0);
                B2c[nf-3] = gamma/16.0+beta0*CF*pi2/6.0;
                B3c[nf-3] = (7358.86-721.516*nf+20.5951*nf*nf)/4/4/4-(beta1*H1()+2*beta0*(H2(nf)-0.5*H1()*H1()));
                break;
            case PT::qg:
                A2c[nf-3] = (CA+CF)*0.25*K;
                B1c[nf-3] = (-CA*beta0-0.75*CF);
                break;
        }

        // Adjust B2 based on the scheme choice
        if(scheme == "CSS") {
            B2c[nf-3] += beta0*H1();
            B3c[nf-3] += beta1*H1()+2*beta0*(H2(nf)-0.5*H1()*H1());
        }

        // Scale Dependent Values
        A2Coeff[nf-3] = A2c[nf-3] - A1Coeff*beta0*log(B0/C1); 
        A3Coeff[nf-3] = A3c[nf-3] - 2*A2c[nf-3]*beta0*log(B0/C1)-A1Coeff/2.0*beta1*log(B0/C1)+A1Coeff*pow(beta0*log(B0/C1),2);
        B1Coeff[nf-3] = B1c[nf-3] - A1Coeff*log(pow(B0*C2/C1,2));
        B2Coeff[nf-3] = B2c[nf-3] - A2c[nf-3]*log(pow(B0*C2/C1,2))+beta0*(A1Coeff*pow(log(B0/C1),2)+B1c[nf-3]*log(C2)-A1Coeff*pow(log(C2),2)); 
        B3Coeff[nf-3] = B3c[nf-3] - A3c[nf-3]*log(pow(B0*C2/C1,2))+2*beta0*(A1Coeff*pow(log(B0/C1),2)+B1c[nf-3]*log(C2)-A1Coeff*pow(log(C2),2))
                                  + 0.25*beta1*(A2c[nf-3]*pow(log(B0/C1),2)+B1c[nf-3]*log(C2)-A2c[nf-3]*pow(log(C2),2));

//JI Comment out now while improving the speed of the code.
//        if(HasJet) {
//            NonUniversal(nf,ABCoefficients);
//        }
        
    }
}

double Process::GetA(int nf, double as) {
    if(A==1) return as*A1Coeff;
    if(A==2) return as*(A1Coeff+as*A2Coeff[nf-3]);
    if(A==3) return as*(A1Coeff+as*(A2Coeff[nf-3]+as*A3Coeff[nf-3]));
}

double Process::GetB(int nf, double as) {
    if(B==1) return as*B1Coeff[nf-3];
    if(B==2) return as*(B1Coeff[nf-3]+as*B2Coeff[nf-3]);
    if(B==3) return as*(B1Coeff[nf-3]+as*(B2Coeff[nf-3]+as*B3Coeff[nf-3]));
}

double Process::GetD(int nf, double as) {
    return as*DCoeff;
}

double Process::GetM(int nf, double as) {
    return as*MCoeff;
}

double Process::Conv(int pid, double x, double amu, int nf) {
    if(x == 1) return 0;
    if(std::abs(pid)==5&&amu<mb) return 0;
    switch(PType){
        case PartType::qq:
            if(pid == 0) throw std::runtime_error("Process: Invalid pid in convolution");
            if(iProc == 0) {
                return QConv(pid, x, amu, nf);
//                return QConvQ(pid, x, amu,nf) + QConvG(0, x, amu,nf) + QConvGG(0, x, amu,nf) + QConvQQ(-pid, x, amu,nf) + QConvQQP(pid, x, amu,nf);
            } else if(iProc == 1) {
                return QConvQ(pid, x, amu,nf);
            } else if(iProc == 2) {
                return QConvG(0, x, amu,nf);
            } else if(iProc == 3) {
                return QConvGG(0, x, amu,nf);
            } else if(iProc == 4) {
                return QConvQQ(-pid, x, amu,nf);
            } else if(iProc == 5) {
                return QConvQQP(pid, x, amu,nf);
            } else {
                throw std::runtime_error("Invalid iProc");
            }
            break;
        case PartType::gg:
            if(pid != 0) throw std::runtime_error("Process: Invalid pid in convolution");
            if(iProc == 0) {
                return GConvG(0, x, amu,nf) + GConvG1G(0, x, amu,nf) + GConvG1Q(0,x,amu,nf) + GConvG1G(0,x,amu,nf);
            } else if(iProc == 1) {
                return GConvQ(0,x,amu,nf);
            } else if(iProc == 2) {
                return GConvG(0, x, amu,nf);
            } else if(iProc == 3) {
                return GConvG1G(0, x, amu,nf);
            } else if(iProc == 4) {
                return GConvG1Q(0,x,amu,nf);
            } else {
                throw std::runtime_error("Process: Invalid iProc");
            }
            break;
    }
}

std::mutex testlock;

double Process::QConv(int pid, double x, double amu,int nf) {
    double fpdf = pdf -> Apdf(pid, x, amu);
    double alpi = pdf -> Alpi(amu);
    if(C == 0) return fpdf;
    else if(C > 0 && C < 3) {
        double c0 = fpdf, c1 = 0, c2 = 0, c3 = 0;
        double uplim = 1.0;
        double dnlim = x;
        auto boundCxF = std::function<double(double)>(std::bind(&Process::CxF,this,pid,x,amu,nf,std::placeholders::_1));
        Integrate CxFInt(boundCxF);
        c1 = CxFInt.AdaptiveIntegrate(dnlim, uplim,1E-16,1E-4,0);
//        testH2.lock();
//        std::cout << C1ConvF(pid,x,amu)*alpi << "\t" << c1 << "\t" << C1ConvF(pid,x,amu)*alpi-c1 << std::endl;
//        testH2.unlock();
        if(scheme == "CSS") {
            if(C == 1) {
                c1 += 0.5*fpdf*H1()*alpi;
            } else if (C == 2) {
                c1 += 0.5*fpdf*H1()*alpi;
                c1 += 0.5*(H2(nf)-0.25*pow(H1(),2))*fpdf*pow(alpi,2); 
            }
        }
        double err;
        if(iCFlags > 4) {
            double logTerm = log(pow(B0*C2/C1,2));
            c2 = (-0.25*A1Coeff*pow(logTerm,2)+0.5*B1c[nf-3]*logTerm)*fpdf*alpi;
            c3 = -log(C3/B0)*P1ConvF(pid,x,amu)*alpi;
            if(C == 2) {
                double beta0 = (11*CA-2*nf)/6.0;
                double L = 1.0/32.0*pow(A1Coeff*logTerm*logTerm,2)-1.0/8.0*A1Coeff*beta0*log(pow(C3/B0,2))*pow(logTerm,2)
                         - 1.0/8.0*A1Coeff*B1c[nf-3]*pow(logTerm,3)-1.0/24.0*A1Coeff*beta0*pow(logTerm,3)-0.25*A2c[nf-3]*pow(logTerm,2)
                         + 1.0/4.0*beta0*B1c[nf-3]*log(pow(C3/B0,2))*logTerm+1.0/8.0*pow(B1c[nf-3]*logTerm,2)+1.0/8.0*beta0*B1c[nf-3]*pow(logTerm,2)
                         + 1.0/2.0*B2c[nf-3]*logTerm;
                if(scheme == "CSS") {
                    L += (-1.0/4.0*A1Coeff*pow(logTerm,2)+1.0/2.0*B1c[nf-3]*logTerm)*0.5*H1();
                }
                double c4 = beta0/2.0*C1ConvF(pid,x,amu)-C1P1ConvF(pid,x,amu)-P2ConvF(pid,x,amu);
                c4 *= log(C3/B0);
                c4 += 0.5*P1P1ConvF(pid,x,amu)*pow(log(C3/B0),2);
                c4 += L*fpdf;
                c3 += c4*alpi*alpi;
            }
        }
        if(C == 1) return c0+c1+c2+c3;
        auto boundSxF = std::function<double(double)>(std::bind(&Process::SxF,this,pid,x,amu,std::placeholders::_1));
        Integrate SxFInt(boundSxF);
        c1 += 0.5*((7.0*ZETA3/2.0-101.0/27.0)*CA*CF+14.0/27.0*CF*nf)*(SxFInt.AdaptiveIntegrate(dnlim, uplim,1E-16,1E-4,0)+log(1-x)*fpdf*alpi*alpi);
        return c0+c1+c2+c3;
    } else {
        throw std::runtime_error("Process: Invalid C order");
    }
}

double Process::QConvQ(int pid, double x, double amu,int nf) {
    double fpdf = pdf -> Apdf(pid, x, amu);
    double alpi = pdf -> Alpi(amu);
    if(C == 0) return fpdf;
    else if(C > 0 && C < 3) {
        double c0 = fpdf, c1 = 0, c2 = 0, c3 = 0;
        double uplim = 1.0;
        double dnlim = x;
        auto boundCxF = std::function<double(double)>(std::bind(&Process::CxFQQ,this,pid,x,amu,nf,std::placeholders::_1));
        Integrate CxFInt(boundCxF);
        c1 = CxFInt.AdaptiveIntegrate(dnlim, uplim,1E-16,1E-4,0);
        if(scheme == "CSS") {
            if(C == 1) {
                c1 += 0.5*fpdf*H1()*alpi;
            } else if (C == 2) {
                c1 += 0.5*fpdf*H1()*alpi;
                c1 += (C1ConvF(pid,x,amu)*0.5*H1()*alpi+0.5*(H2(nf)-0.25*pow(H1(),2))*fpdf*pow(alpi,2)); 
            }
        }
        double err;
        if(iCFlags > 4) {
            double logTerm = log(pow(B0*C2/C1,2));
            c2 = (-0.25*A1Coeff*pow(logTerm,2)+0.5*B1c[nf-3]*logTerm)*fpdf*alpi;
            c3 = -log(C3/B0)*P1ConvF(pid,x,amu)*alpi;
            if(C == 2) {
                double beta0 = (11*CA-2*nf)/6.0;
                double L = 1.0/32.0*pow(A1Coeff*logTerm*logTerm,2)-1.0/8.0*A1Coeff*beta0*log(pow(C3/B0,2))*pow(logTerm,2)
                         - 1.0/8.0*A1Coeff*B1c[nf-3]*pow(logTerm,3)-1.0/24.0*A1Coeff*beta0*pow(logTerm,3)-0.25*A2c[nf-3]*pow(logTerm,2)
                         + 1.0/4.0*beta0*B1c[nf-3]*log(pow(C3/B0,2))*logTerm+1.0/8.0*pow(B1c[nf-3]*logTerm,2)+1.0/8.0*beta0*B1c[nf-3]*pow(logTerm,2)
                         + 1.0/2.0*B2c[nf-3]*logTerm;
                if(scheme == "CSS") {
                    L += (-1.0/4.0*A1Coeff*pow(logTerm,2)+1.0/2.0*B1c[nf-3]*logTerm)*0.5*H1();
                }
                double c4 = beta0/2.0*C1ConvF(pid,x,amu)-C1P1ConvF(pid,x,amu)-P2ConvF(pid,x,amu);
                c4 *= log(C3/B0);
                c4 += 0.5*P1P1ConvF(pid,x,amu)*pow(log(C3/B0),2);
                c4 += L*fpdf;
                c3 += c4*alpi*alpi;
            }
        }
        if(C == 1) return c0+c1+c2+c3;
        auto boundSxF = std::function<double(double)>(std::bind(&Process::SxF,this,pid,x,amu,std::placeholders::_1));
        Integrate SxFInt(boundSxF);
        c1 += 0.5*((7.0*ZETA3/2.0-101.0/27.0)*CA*CF+14.0/27.0*CF*nf)*(SxFInt.AdaptiveIntegrate(dnlim, uplim,1E-16,1E-4,0)+log(1-x)*fpdf*alpi*alpi);
        return c0+c1+c2+c3;
    } else {
        throw std::runtime_error("Process: Invalid C order");
    }
}

double Process::QConvG(int pid, double x, double amu,int nf) {
    if(C == 0) return 0;
    else if(C > 0) {
        double uplim = 1.0;
        double dnlim = x;
        double alpi = pdf -> Alpi(amu);
        auto boundCxF = std::function<double(double)>(std::bind(&Process::CxFQG,this,pid,x,amu,nf,std::placeholders::_1));
        Integrate CxFInt(boundCxF);
        return CxFInt.AdaptiveIntegrate(dnlim, uplim,1E-16,1E-4,0);
    } else {
        throw std::runtime_error("Process: Invalid C order");
    }
}

double Process::QConvGG(int pid, double x, double amu,int nf) {
    if(C < 2) return 0;
    else if(C > 3) throw std::runtime_error("Process: Invalid C order");
    double uplim = 1.0;
    double dnlim = x;
    auto boundCxF = std::function<double(double)>(std::bind(&Process::CxFGG2,this,pid,x,amu,nf,std::placeholders::_1));
    Integrate CxFInt(boundCxF);
    return CxFInt.AdaptiveIntegrate(dnlim, uplim,1E-16,1E-4,0);
}

double Process::QConvQQ(int pid, double x, double amu, int nf) {
    if(C < 2) return 0;
    else if(C > 3) throw std::runtime_error("Process: Invalid C order");
    double uplim = 1.0;
    double dnlim = x;
    auto boundCxF = std::function<double(double)>(std::bind(&Process::CxFQQB,this,pid,x,amu,nf,std::placeholders::_1));
    Integrate CxFInt(boundCxF);
    return CxFInt.AdaptiveIntegrate(dnlim, uplim,1E-16,1E-4,0);
}

double Process::QConvQQP(int pid, double x, double amu,int nf) {
    if(C < 2) return 0;
    else if(C > 3) throw std::runtime_error("Process: Invalid C order");
    double uplim = 1.0;
    double dnlim = x;
    auto boundCxF = std::function<double(double)>(std::bind(&Process::CxFQQP,this,pid,x,amu,nf,std::placeholders::_1));
    Integrate CxFInt(boundCxF);
    return CxFInt.AdaptiveIntegrate(dnlim, uplim,1E-16,1E-4,0);
}

double Process::GConvQ(int pid, double x, double amu,int nf) {
    if(C == 0) return 0;
    else if(C > 0 && C < 3) {
        double fpdf = pdf -> Apdf(pid, x, amu);
        double alpi = pdf -> Alpi(amu);
        double uplim = 1.0;
        double dnlim = x;
        auto boundCxF = std::function<double(double)>(std::bind(&Process::CxFGQ,this,pid,x,amu,nf,std::placeholders::_1));
        Integrate CxFInt(boundCxF);
        return CxFInt.AdaptiveIntegrate(dnlim, uplim,1E-16,1E-4,0);
    } else {
        throw std::runtime_error("Process: Invalid C order");
    }
}

double Process::GConvG(int pid, double x, double amu, int nf) {
    double fpdf = pdf -> Apdf(pid, x, amu);
    double alpi = pdf -> Alpi(amu);
    if(C == 0) return fpdf;
    else if(C > 0 && C < 3) {
        double c0, c1, c2, c3;
        c0 = fpdf;
        double uplim = 1.0;
        double dnlim = x;
        auto boundCxF = std::function<double(double)>(std::bind(&Process::CxFGG,this,pid,x,amu,nf,std::placeholders::_1));
        Integrate CxFInt(boundCxF);
        c1 = CxFInt.AdaptiveIntegrate(dnlim, uplim,1E-16,1E-4,0);
        if(C == 1) return c0+c1;
        auto boundSxF = std::function<double(double)>(std::bind(&Process::SxF,this,pid,x,amu,std::placeholders::_1));
        Integrate SxFInt(boundSxF);
        c1 += ((-101.0/27.0+3.5*ZETA3)*CA*CA+14.0/27.0*CA*nf)*SxFInt.AdaptiveIntegrate(dnlim, uplim,1E-16,1E-4,0);
        return c0+c1; 
    } else {
        throw std::runtime_error("Process: Invalid C order");
    }
}

double Process::GConvG1G(int pid, double x, double amu, int nf) {
    if(C == 0) return 0;
    else if(C > 0 && C < 3) {
        double fpdf = pdf -> Apdf(pid, x, amu);
        double alpi = pdf -> Alpi(amu);
        double uplim = 1.0;
        double dnlim = x;
        auto boundCxF = std::function<double(double)>(std::bind(&Process::GxFGG,this,pid,x,amu,nf,std::placeholders::_1));
        Integrate CxFInt(boundCxF);
        return CxFInt.AdaptiveIntegrate(dnlim, uplim,1E-16,1E-4,0);
    } else {
        throw std::runtime_error("Process: Invalid C order");
    }
}

double Process::GConvG1Q(int pid, double x, double amu,int nf) {
    if(C == 0) return 0;
    else if(C > 0 && C < 3) {
        double fpdf = pdf -> Apdf(pid, x, amu);
        double alpi = pdf -> Alpi(amu);
        double uplim = 1.0;
        double dnlim = x;
        auto boundCxF = std::function<double(double)>(std::bind(&Process::GxFGQ,this,pid,x,amu,nf,std::placeholders::_1));
        Integrate CxFInt(boundCxF);
        return CxFInt.AdaptiveIntegrate(dnlim, uplim,1E-16,1E-4,0);
    } else {
        throw std::runtime_error("Process: Invalid C order");
    }
}

double Process::SxF(int pid, double x, double mu, double z){
    double alpi = pdf -> Alphas(mu)/pi;
    double fpdf1 = pdf -> Apdf(pid,x/z,mu), fpdf2 = pdf -> Apdf(pid,x,mu);
    double t1 = fpdf1/z-fpdf2;
    double t2 = 1.0/(1.0-z);

    return t1*t2*pow(alpi,2);
}

double Process::CxF(int pid, double x, double mu, int nf, double z){
    double fpdf = pdf -> Apdf(pid,z,mu);
    double alpi = pdf -> Alphas(mu)/pi;
    double y = x/z;
    int nfEff = pdf -> NFL(mu);

    double t1=1.0/z;
    double t2=0.5*CF*(1-y);
    double t3=0;
    if(C > 1 ){
        t3 = CA*CF*((1.0+y*y)/(1-y)*(-xLi(3,1-y)/2.0+xLi(3,y)-xLi(2,y)*log(y)/2.0-0.5*xLi(2,y)*log(1-y)-1.0/24.0*pow(log(y),3)-0.5*pow(log(1-y),2)*log(y)
           +1.0/12.0*pi2*log(1-y)-pi2/8)+1.0/(1.0-y)*(-0.25*(11-3*y*y)*ZETA3-1.0/48.0*(-y*y+12*y+11)*pow(log(y),2)-1.0/36.0*(83.0*y*y-36.0*y+29.0)*log(y)+pi2*y/4.0)
           +(1-y)*(xLi(2,y)/2+0.5*log(1-y)*log(y))+(y+100)/27.0+0.25*y*log(1-y));
        t3 += CF*nfEff*((1.0+y*y)/(72.0*(1.0-y))*log(y)*(3.0*log(y)+10.0)+(-19.0*y-37.0)/108.0);
        t3 += CF*CF*((1.0+y*y)/(1.0-y)*(xLi(3,1-y)/2.0-5.0*xLi(3,y)/2.0+0.5*xLi(2,y)*log(1.0-y)+3.0*xLi(2,y)*log(y)/2.0+0.75*log(y)*pow(log(1.0-y),2)+0.25*pow(log(y),2)*log(1-y)
           -1.0/12.0*pi2*log(1-y)+5*ZETA3/2.0)+(1-y)*(-xLi(2,y)-1.5*log(1-y)*log(y)+2.0*pi2/3.0-29.0/4.0)+1.0/24.0*(1+y)*pow(log(y),3)
            +1.0/(1.0-y)*(1.0/8.0*(-2*y*y+2*y+3)*pow(log(y),2)+0.25*(17*y*y-13*y+4)*log(y))-y/4.0*log(1-y));
        t3 += CF*(1/y*(1-y)*(2*y*y-y+2)*(xLi(2,y)/6+1.0/6.0*log(1-y)*log(y)-pi2/36)+1/(216*y)*(1-y)*(136*y*y-143*y+172)-1.0/48.0*(8*y*y+3*y+3)*pow(log(y),2)
           +1.0/36.0*(32*y*y-30*y+21)*log(y)+1.0/24.0*(1+y)*pow(log(y),3));
        t3 -= CF*CF/4.0*((2*pi2-18)*(1-y)-(1+y)*log(y));
        t3 /= 2.0;
        if(scheme=="CSS") {
            t3 += 0.25*CF*(1-y)*H1();
        }
        t2 += t3*alpi;
    } 
   
    double CxFQQ = t1*t2*alpi*fpdf;

    fpdf = pdf -> Apdf(0,z,mu);

    t2=0.5*y*(1-y);
    t3=0;
    if(C > 1) {
        t3 = CA*(-1/(12*y)*(1-y)*(11*y*y-y+2)*xLi(2,1-y)+(2*y*y-2*y+1)*(xLi(3,1-y)/8-xLi(2,1-y)*log(1-y)/8+pow(log(1-y),3)/48)
           + (2*y*y+2*y+1)*(3*xLi(3,-y)/8+xLi(3,1/(1+y))/4.0-xLi(2,-y)*log(y)/8-pow(log(1+y),3)/24+pow(log(y),2)*log(1+y)/16.0+pi2/48*log(1+y))
           +0.25*y*(1+y)*xLi(2,-y)+y*xLi(3,y)-0.5*y*xLi(2,1-y)*log(y)-y*xLi(2,y)*log(y)-3.0/8.0*(2*y*y+1)*ZETA3-149*y*y/216.0-(44*y*y-12*y+3)/96*pow(log(y),2)
           +(68*y*y+6*pi2*y-30*y+21)/72.0*log(y)+pi2*y/24.0+43*y/48.0+43/(108*y)+(2*y+1)/48.0*pow(log(y),3)-0.5*y*log(1-y)*pow(log(y),2)-(1-y)/8.0*y*pow(log(1-y),2)
           +0.25*y*(1+y)*log(1+y)*log(y)+(3-4*y)/16.0*y*log(1-y)-35.0/48.0);
        t3 += CF*((2*y*y-2*y+1)*(ZETA3-xLi(3,1-y)/8.0-xLi(3,y)/8.0+xLi(2,1-y)*log(1-y)/8.0+xLi(2,y)*log(y)/8.0-pow(log(1-y),3)/48.0
           +log(y)*pow(log(1-y),2)/16.0+pow(log(y),2)*log(1-y)/16.0)-3*y*y/8.0-(4*y*y-2*y+1)/96.0*pow(log(y),3)+(-8*y*y+12*y+1)/64.0*pow(log(y),2)
           +(-8*y*y+23*y+8)/32.0*log(y)+5*pi2/24.0*(1-y)*y+11*y/32.0+(1-y)*y/8.0*pow(log(1-y),2)-0.25*(1-y)*y*log(1-y)*log(y)-(3-4*y)*y/16.0*log(1-y)-9.0/32.0);
        t3 -= CF/4.0*(y*log(y)+0.5*(1-y*y)+(pi2-8)*y*(1-y));
        if(scheme=="CSS") {
            t3 += 0.25*y*(1-y)*H1();
        }
        t2 += t3*alpi;
    }
    double CxFQG = t1*t2*alpi*fpdf;

//    double CxFGG = 0;
//    if(C > 1) {
//        t2=-0.5*y*(1-y+0.5*(1+y)*log(y));
//        CxFGG = t1*t2*pow(alpi,2)*fpdf;
//    }


    double CxFQQB = 0;
    if(C > 1) {
        fpdf = pdf -> Apdf(-pid,z,mu);
        t2=CF*(CF-0.5*CA)*((1+y*y)/(1+y)*(3*xLi(3,-y)/2.0+xLi(3,y)+xLi(3,1/(1+y))-xLi(2,-y)*log(y)/2.0-xLi(2,y)*log(y)/2.0-pow(log(y),3)/24.0-pow(log(1+y),3)/6.0
             +0.25*log(1+y)*pow(log(y),2)+pi2/12.0*log(1+y)-3*ZETA3/4.0)+(1-y)*(xLi(2,y)/2.0+0.5*log(1-y)*log(y)+15.0/8.0)
             -0.5*(1+y)*(xLi(2,-y)+log(y)*log(1+y))+pi2/24.0*(y-3)+(11*y+3)/8.0*log(y));
        t2+=CF*(1/(12*y)*(1-y)*(2*y*y-y+2)*(xLi(2,y)+log(1-y)*log(y)-pi2/6.0)+1/(432*y)*(1-y)*(136*y*y-143*y+172)-(8*y*y+3*y+3)/96.0*pow(log(y),2)
            +(32*y*y-30*y+21)/72.0*log(y)+(1+y)/48.0*pow(log(y),3));
        CxFQQB = t1*t2*pow(alpi,2)*fpdf;
    }

    double CxFQQP = 0;
    if(C > 1) {
        fpdf = 0;
        for(int i = -5; i <= 5; i++){
            if(std::abs(i) == std::abs(pid) || i == 0) continue;
            fpdf += pdf -> Apdf(i,z,mu);
        }

        t2=CF*((1-y)/(12*y)*(2*y*y-y+2)*(xLi(2,y)+log(1-y)*log(y)-pi2/6)+(1-y)/(432*y)*(136*y*y-143*y+172)+(1+y)/48.0*pow(log(y),3)
                -(8*y*y+3*y+3)/96.0*pow(log(y),2)+(32*y*y-30*y+21)/72.0*log(y));

        CxFQQP = t1*t2*pow(alpi,2)*fpdf;
    }

//    return CxFQQ + CxFQG + CxFGG + CxFQQB + CxFQQP; 
    return CxFQQ + CxFQG + CxFQQB + CxFQQP; 
}

double Process::CxFQQ(int pid, double x, double mu, int nf, double z){
    double fpdf = pdf -> Apdf(pid,z,mu);
    double alpi = pdf -> Alphas(mu)/pi;
    double y = x/z;
    int nfEff = pdf -> NFL(mu);

    double t1=1.0/z;
    double t2=0.5*CF*(1-y);
    double t3=0;
    if(C > 1 ){//&& std::abs(y-1) > 1E-16) {
        t3 = CA*CF*((1.0+y*y)/(1-y)*(-xLi(3,1-y)/2.0+xLi(3,y)-xLi(2,y)*log(y)/2.0-0.5*xLi(2,y)*log(1-y)-1.0/24.0*pow(log(y),3)-0.5*pow(log(1-y),2)*log(y)
           +1.0/12.0*pi2*log(1-y)-pi2/8)+1.0/(1.0-y)*(-0.25*(11-3*y*y)*ZETA3-1.0/48.0*(-y*y+12*y+11)*pow(log(y),2)-1.0/36.0*(83.0*y*y-36.0*y+29.0)*log(y)+pi2*y/4.0)
           +(1-y)*(xLi(2,y)/2+0.5*log(1-y)*log(y))+(y+100)/27.0+0.25*y*log(1-y));
        t3 += CF*nfEff*((1.0+y*y)/(72.0*(1.0-y))*log(y)*(3.0*log(y)+10.0)+(-19.0*y-37.0)/108.0);
        t3 += CF*CF*((1.0+y*y)/(1.0-y)*(xLi(3,1-y)/2.0-5.0*xLi(3,y)/2.0+0.5*xLi(2,y)*log(1.0-y)+3.0*xLi(2,y)*log(y)/2.0+0.75*log(y)*pow(log(1.0-y),2)+0.25*pow(log(y),2)*log(1-y)
           -1.0/12.0*pi2*log(1-y)+5*ZETA3/2.0)+(1-y)*(-xLi(2,y)-1.5*log(1-y)*log(y)+2.0*pi2/3.0-29.0/4.0)+1.0/24.0*(1+y)*pow(log(y),3)
            +1.0/(1.0-y)*(1.0/8.0*(-2*y*y+2*y+3)*pow(log(y),2)+0.25*(17*y*y-13*y+4)*log(y))-y/4.0*log(1-y));
        t3 += CF*(1/y*(1-y)*(2*y*y-y+2)*(xLi(2,y)/6+1.0/6.0*log(1-y)*log(y)-pi2/36)+1/(216*y)*(1-y)*(136*y*y-143*y+172)-1.0/48.0*(8*y*y+3*y+3)*pow(log(y),2)
           +1.0/36.0*(32*y*y-30*y+21)*log(y)+1.0/24.0*(1+y)*pow(log(y),3));
        t3 -= CF*CF/4.0*((2*pi2-18)*(1-y)-(1+y)*log(y));
        t3 /= 2.0;
        t2 += t3*alpi;
    } 
   
    return t1*t2*alpi*fpdf;
}

double Process::CxFQG(int pid, double x, double mu, int nf, double z){
    double alpi = pdf -> Alphas(mu)/pi;
    double y = x/z;
    double fpdf = pdf -> Apdf(pid,z,mu);

    double t1=1.0/z;
    double t2=0.5*y*(1-y);
    double t3=0;
    if(C > 1) {
        t3 = CA*(-1/(12*y)*(1-y)*(11*y*y-y+2)*xLi(2,1-y)+(2*y*y-2*y+1)*(xLi(3,1-y)/8.0-xLi(2,1-y)*log(1-y)/8.0+pow(log(1-y),3)/48.0)
           + (2*y*y+2*y+1)*(3*xLi(3,-y)/8.0+xLi(3,1/(1+y))/4.0-xLi(2,-y)*log(y)/8.0-pow(log(1+y),3)/24.0+pow(log(y),2)*log(1+y)/16.0+pi2/48.0*log(1+y))
           +0.25*y*(1+y)*xLi(2,-y)+y*xLi(3,y)-0.5*y*xLi(2,1-y)*log(y)-y*xLi(2,y)*log(y)-3.0/8.0*(2*y*y+1)*ZETA3-149*y*y/216.0-(44*y*y-12*y+3)/96.0*pow(log(y),2)
           +(68*y*y+6*pi2*y-30*y+21)/72.0*log(y)+pi2*y/24.0+43*y/48.0+43/(108*y)+(2*y+1)/48.0*pow(log(y),3)-0.5*y*log(1-y)*pow(log(y),2)-(1-y)/8.0*y*pow(log(1-y),2)
           +0.25*y*(1+y)*log(1+y)*log(y)+(3-4*y)/16.0*y*log(1-y)-35.0/48.0);
        t3 += CF*((2*y*y-2*y+1)*(ZETA3-xLi(3,1-y)/8.0-xLi(3,y)/8.0+xLi(2,1-y)*log(1-y)/8.0+xLi(2,y)*log(y)/8.0-pow(log(1-y),3)/48.0
           +log(y)*pow(log(1-y),2)/16.0+pow(log(y),2)*log(1-y)/16.0)-3*y*y/8.0-(4*y*y-2*y+1)/96.0*pow(log(y),3)+(-8*y*y+12*y+1)/64.0*pow(log(y),2)
           +(-8*y*y+23*y+8)/32.0*log(y)+5*pi2/24.0*(1-y)*y+11*y/32.0+(1-y)*y/8.0*pow(log(1-y),2)-0.25*(1-y)*y*log(1-y)*log(y)-(3-4*y)*y/16.0*log(1-y)-9.0/32.0);
        t3 -= CF/4.0*(y*log(y)+0.5*(1-y*y)+(pi2/2.0-4)*y*(1-y));
        t2 += t3*alpi;
    }
    return t1*t2*alpi*fpdf;
}

double Process::CxFGG(int pid, double x, double mu, int nf, double z){
    if(C < 2) return 0;
    double alpi = pdf -> Alphas(mu)/pi;
    double y = x/z;
    double fpdf = pdf -> Apdf(pid,z,mu);

    double t1=1.0/z;
    double t2=CA*CA*(pow(1+y+y*y,2)/(y*(1+y))*(2*xLi(3,y/(1+y))-xLi(3,-y))+(2-17*y-22*y*y-10*y*y*y-12*pow(y,4))/(2*y*(1+y))*ZETA3
             - (5-y+5*y*y+y*y*y-5*pow(y,4)+pow(y,5))/(y*(1-y)*(1+y))*(xLi(3,y)-ZETA3)+xLi(2,y)*log(y)/(1-y)*(3-y+3*y*y+y*y*y-3*pow(y,4)+pow(y,5))/(y*(1+y))
             + pow(1+y+y*y,2)/(y*(1+y))*(log(y)*xLi(2,-y)-1.0/3.0*pow(log(1+y),3)+pi2/6.0*log(1+y))
             + (1-y)/(3*y)*(11-y+11*y*y)*xLi(2,1-y)+y/12.0*log(1-y)-pow(log(y),3)*pow(1+y-y*y,2)/(6*(1-y)*(1+y))
             + pow(log(y),2)*(pow(1-y+y*y,2)/(2*y*(1-y))*log(1-y)-pow(1+y+y*y,2)/(2*y*(1+y))*log(1+y)+(25-11*y+44*y*y)/24)
             + log(y)*(pow(1+y+y*y,2)/(y*(1+y))*pow(log(1+y),2)+pow(1-y+y*y,2)/(2*y*(1-y))*pow(log(1-y),2)-(72+773*y+149*y*y+536*y*y*y)/(72*y))
             + 517.0/27.0-449.0/(27*y)-380*y/27.0+835*y*y/54.0);
           t2+=CA*nf*((1+y)/12.0*pow(log(y),2)+(13+10*y)/36*log(y)-y*log(1-y)/12.0-83.0/54.0+121/(108*y)+55.0/54.0*y-139.0/108.0*y*y);
           t2+=CF*nf*((1+y)/12.0*pow(log(y),3)+(3+y)/8.0*pow(log(y),2)+1.5*(1+y)*log(y)-(1-y)/(6*y)*(1-23*y+y*y));
           t2+=CA*CA*((1+y)/y*log(y)+2*(1-y)/y);
           t2/=2;

    return t1*t2*pow(alpi,2)*fpdf;

}

double Process::CxFGG2(int pid, double x, double mu, int nf, double z){
    if(C < 2) return 0;
    double alpi = pdf -> Alphas(mu)/pi;
    double y = x/z;
    double fpdf = pdf -> Apdf(pid,z,mu);

    double t1=1.0/z;
    double t2=-0.5*y*(1-y+0.5*(1+y)*log(y));
        
    return t1*t2*pow(alpi,2)*fpdf;

}

double Process::CxFGQ(int pid, double x, double mu, int nf, double z){
    double alpi = pdf -> Alphas(mu)/pi;
    double y = x/z;
    double fpdf = 0;
    for(int i = -5; i <= 5; i++){
        if(i == 0) continue;
        fpdf += pdf -> Apdf(i,z,mu);
    }

    double t1=1.0/z;
    double t2=0.5*CF*y;
    double t3=0;
    if(C > 1) {
        double poly = 1+pow(1+y,2);
        t3=CF*CF*((2-y)/48.0*pow(log(y),3)-(3*y+4)/32*pow(log(y),2)+5*(y-3)/16*log(y)+1.0/12.0*(1/y+y/2-1)*pow(log(1-y),3)+1.0/16.0*(y+6/y-6)*pow(log(1-y),2)
          + (5*y/8.0+2/y-2)*log(1-y)+5.0/8.0-13.0/16.0*y);
        t3+=CF*nf*(poly/(24*y)*pow(log(1-y),2)+(y+5/y-5)/18*log(1-y)-14.0/27.0+14.0/(27.0*y)+13/108.0*y);
        t3+=CF*CA*(-poly/(2*y)*xLi(3,1/(1+y))+(0.5-5/(2*y)-5.0/4.0*y)*xLi(3,y)-3/(4*y)*poly*xLi(3,-y)
           +(2-11/(6*y)-0.5*y+y*y/3.0+(-0.5+1.5/y+0.75*y)*log(y))*xLi(2,y)+(0.25*y+poly/(4*y)*log(y))*xLi(2,-y)
           +poly/(12*y)*pow(log(1+y),3)-1/(24*y)*(poly*(3*pow(log(y),3)+pi2)-6*y*y*log(y))*log(1+y)
           -poly/(24*y)*pow(log(1-y),3)+1/(48*y)*(6*poly*log(y)-5*y*y-22*(1-y))*pow(log(1-y),2)
           +1/(72*y)*(-152+152*y-43*y*y+6*(-22+24*y-9*y*y+4*y*y*y)*log(y)+9*poly*pow(log(y),2))*log(1-y)
           -(1+y/2)/12*pow(log(y),3)+(36+9*y+8*y*y)/48*pow(log(y),2)+(-107.0/24.0-1/y+y/12-11.0/9.0*y*y)*log(y)
           +(4*ZETA3-503.0/54.0+11.0/36.0*pi2)/y+1007.0/108.0-pi2/3-2.5*ZETA3+y*(pi2/3+2*ZETA3-133.0/108.0)+y*y*(38.0/27.0-pi2/18));
        t3+=0.75*CF*CF*y+CF*CA/y*((1+y)*log(y)+2*(1-y)-(5+pi2)/4*y*y);
    }
    t2 += t3*alpi;

    return t1*t2*alpi*fpdf;
}

double Process::CxFQQB(int pid, double x, double mu, int nf, double z){
    if(C < 2) return 0;
    double alpi = pdf -> Alphas(mu)/pi;
    double y = x/z;
    double fpdf = pdf -> Apdf(pid,z,mu);

    double t1=1.0/z;
    double t2=CF*(CF-0.5*CA)*((1+y*y)/(1+y)*(3*xLi(3,-y)/2+xLi(3,y)+xLi(3,1/(1+y))-xLi(2,-y)*log(y)/2-xLi(2,y)*log(y)/2-pow(log(y),3)/24-pow(log(1+y),3)/6
             +0.25*log(1+y)*pow(log(y),2)+pi2/12*log(1+y)-3*ZETA3/4)+(1-y)*(xLi(2,y)/2+0.5*log(1-y)*log(y)+15.0/8.0)
             -0.5*(1+y)*(xLi(2,-y)+log(y)*log(1+y))+pi2/24*(y-3)+(11*y+3)/8*log(y));
    t2+=CF*(1/(12*y)*(1-y)*(2*y*y-y+2)*(xLi(2,y)+log(1-y)*log(y)-pi2/6)+1/(432*y)*(1-y)*(136*y*y-143*y+172)-(8*y*y+3*y+3)/96*pow(log(y),2)
        +(32*y*y-30*y+21)/72*log(y)+(1+y)/48*pow(log(y),3));

    return t1*t2*pow(alpi,2)*fpdf;
}

double Process::CxFQQP(int pid, double x, double mu, int nf, double z){
    if(C < 2) return 0;
    double alpi = pdf -> Alphas(mu)/pi;
    double y = x/z;
    double fpdf = 0;
    for(int i = -5; i <= 5; i++){
        if(std::abs(i) == std::abs(pid) || i == 0) continue;
        fpdf += pdf -> Apdf(i,z,mu);
    }

    double t1=1.0/z;
    double t2=CF*((1-y)/(12*y)*(2*y*y-y+2)*(xLi(2,y)+log(1-y)*log(y)-pi2/6)+(1-y)/(432*y)*(136*y*y-143*y+172)+(1+y)/48*pow(log(y),3)
            -(8*y*y+3*y+3)/96.0*pow(log(y),2)+(32*y*y-30*y+21)/72*log(y));

    return t1*t2*pow(alpi,2)*fpdf;
}

double Process::GxFGQ(int pid, double x, double mu, int nf, double z){
    double alpi = pdf -> Alphas(mu)/pi;
    double y = x/z;
    double fpdf = 0;
    for(int i = -5; i <= 5; i++){
        if(i == 0) continue;
        fpdf += pdf -> Apdf(i,z,mu);
    }

    double t1=1.0/z;
    double t2=CF*(1-y)/y;

    return t1*t2*fpdf*alpi;
}

double Process::GxFGG(int pid, double x, double mu, int nf, double z){
    double alpi = pdf -> Alphas(mu)/pi;
    double y = x/z;
    double fpdf = pdf -> Apdf(pid,z,mu);

    double t1=1.0/z;
    double t2=CA*(1-y)/y;

    return t1*t2*fpdf*alpi;
}

double Process::SplitSud(int pid, double x, double mu, double qt){
    switch(PType){
        case PartType::qq:
            if(pid==0) return Split(pid,x,mu);
            else return Split(pid,x,mu)+ASud(mu,qt)*pdf->Apdf(pid,x,mu);
            break;
        case PartType::gg:
            if(pid==0) return Split2(pid,x,mu)+ASud(mu,qt)*pdf->Apdf(pid,x,mu);
            else return Split2(pid,x,mu);
            break;
        case PartType::qg:
            if(pid==0) return Split2(pid,x,mu);
            else return Split(pid,x,mu);
    }
}

double Process::Split(int pid, double x, double mu) {
    if(pid==0){
        auto boundSplitG = std::function<double(double)>(std::bind(&Process::SplitQG,this,pid,x,mu,std::placeholders::_1));
        Integrate SplitGInt(boundSplitG);
        return SplitGInt.AdaptiveIntegrate(x, 1.0,1E-16,1E-4,0);
    } else {
        auto boundSplitQ = std::function<double(double)>(std::bind(&Process::SplitQQ,this,pid,x,mu,std::placeholders::_1));
        Integrate SplitQInt(boundSplitQ);
        return SplitQInt.AdaptiveIntegrate(x, 1.0,1E-16,1E-4,0)-pdf->Apdf(pid,x,mu)*SplitQQ2(x);
    }
}

double Process::Split2(int pid, double x, double mu) {
    if(pid==0){
        int nf = pdf -> NFL(mu);
        auto boundSplitG = std::function<double(double)>(std::bind(&Process::SplitGG,this,pid,x,mu,std::placeholders::_1));
        Integrate SplitGInt(boundSplitG);
        auto boundSplitG2 = std::function<double(double)>(std::bind(&Process::SplitGG2,this,pid,x,mu,std::placeholders::_1));
        Integrate SplitGInt2(boundSplitG2);
        return 6.0*(SplitGInt.AdaptiveIntegrate(x, 1.0,1E-16,1E-4,0)+pdf->Apdf(pid,x,mu)*log(1-x))+SplitGInt2.AdaptiveIntegrate(x,1.0,1E-16,1E-4,0)
            +2.0*pdf->Apdf(pid,x,mu)*(33.0-2.0*nf)/12.0;
    } else {
        auto boundSplitQ = std::function<double(double)>(std::bind(&Process::SplitGQ,this,pid,x,mu,std::placeholders::_1));
        Integrate SplitQInt(boundSplitQ);
        return SplitQInt.AdaptiveIntegrate(x, 1.0,1E-16,1E-4,0);
    }
}

double Process::SplitQQ(int pid, double x, double mu, double z){
    double fpdf1 = pdf -> Apdf(pid,x/z,mu), fpdf2 = pdf -> Apdf(pid,x,mu);
    double t1 = fpdf1/z - fpdf2;
    double t2 = CF*(1.0+z*z)/(1-z);
    return t1*t2;
}

double Process::SplitQQ2(double x) {
    return CF*(-2.0*log(1-x)-x-0.5*x*x);
}

double Process::SplitQG(int pid, double x, double mu, double z) {
    double fpdf = pdf -> Apdf(pid,x/z,mu);
    double t1 = fpdf/z;
    double t2 = 0.5*(z*z+pow(1-z,2));

    return t1*t2;
}

double Process::SplitGG(int pid, double x, double mu, double z) {
    double fpdf1 = pdf -> Apdf(pid,x/z,mu), fpdf2 = pdf -> Apdf(pid,x,mu);
    double t1 = fpdf1/z - fpdf2;
    double t2 = 1.0/(1.0-z);
    return t1*t2;
}

double Process::SplitGG2(int pid, double x, double mu, double z) {
    double fpdf = pdf -> Apdf(pid,x/z,mu);
    double t1 = fpdf/z;
    double t2 = 6.0*(1.0/z-2.0+z*(1-z));
    return t1*t2;
}

double Process::SplitGQ(int pid, double x, double mu, double z) {
    double fpdf = pdf -> Apdf(pid,x/z,mu);
    double t1 = fpdf/z;
    double t2 = (4.0/3.0)*(1.0+pow(1.0-z,2))/z;
    return t1*t2;
}

double Process::ASud(double Q, double qt) {
    int nf = pdf -> NFL(Q);
    return A1Coeff*log(Q*Q/(qt*qt))+B1Coeff[nf-3];
}

//Function to define addition of two vectors for simplicity later
template<typename T>
std::vector<T> operator+(const std::vector<T>& x, const std::vector<T>& y) {
    assert(x.size()==y.size());

    std::vector<T> result;
    result.reserve(x.size());

    std::transform(x.begin(),x.end(),y.begin(),std::back_inserter(result),std::plus<T>());

    return result;
}

//Functions for returning the full error set
//std::vector<double> Process::ConvSet(int pid, double x, double amu, int nf) {
//    if(x == 1) {
//        std::vector<double> result;
//        result.resize(pdf -> GetNPDFs()); 
//        return result;
//    }
//    switch(PType){
//        case PartType::qq:
//            if(pid == 0) throw std::runtime_error("Process: Invalid pid in convolution");
//            if(iProc == 0) {
//                return QConvQSet(pid, x, amu,nf) + QConvGSet(0, x, amu,nf) + QConvGGSet(0, x, amu,nf) + QConvQQSet(-pid, x, amu,nf) + QConvQQPSet(pid, x, amu,nf);
//            } else if(iProc == 1) {
//                return QConvQSet(pid, x, amu,nf);
//            } else if(iProc == 2) {
//                return QConvGSet(0, x, amu,nf);
//            } else if(iProc == 3) {
//                return QConvGGSet(0, x, amu,nf);
//            } else if(iProc == 4) {
//                return QConvQQSet(pid, x, amu,nf);
//            } else if(iProc == 5) {
//                return QConvQQPSet(pid, x, amu,nf);
//            } else {
//                throw std::runtime_error("Invalid iProc");
//            }
//            break;
//        case PartType::gg:
//            if(pid != 0) throw std::runtime_error("Process: Invalid pid in convolution");
//            if(iProc == 0) {
//                return GConvGSet(0, x, amu,nf) + GConvG1GSet(0, x, amu,nf) + GConvG1QSet(0,x,amu,nf) + GConvG1GSet(0,x,amu,nf);
//            } else if(iProc == 1) {
//                return GConvQSet(0,x,amu,nf);
//            } else if(iProc == 2) {
//                return GConvGSet(0, x, amu,nf);
//            } else if(iProc == 3) {
//                return GConvG1GSet(0, x, amu,nf);
//            } else if(iProc == 4) {
//                return GConvG1QSet(0,x,amu,nf);
//            } else {
//                throw std::runtime_error("Process: Invalid iProc");
//            }
//            break;
//    }
//}
//
//std::vector<double> Process::QConvQSet(int pid, double x, double amu,int nf) {
//    std::vector<double> fpdf = pdf -> ApdfSet(pid, x, amu);
//    double alpi = pdf -> Alpi(amu);
//    if(C == 0) return fpdf;
//    else if(C > 0 && C < 3) {
//        std::vector<double> c0 = fpdf, c1, c2, c3;
//        double uplim = 1.0;
//        double dnlim = x;
//        auto boundCxF = std::function<std::vector<double>(double)>(std::bind(&Process::CxFQQSet,this,pid,x,amu,nf,std::placeholders::_1));
//        Integrate CxFInt(boundCxF);
//        c1 = CxFInt.AdaptiveIntegrateVector(dnlim, uplim,1E-16,1E-8,0);
//        if(scheme == "CSS") {
//            if(C == 1) {
//                c1 += 0.5*fpdf*H1()*alpi;
//            } else if (C == 2) {
//                c1 += 0.5*fpdf*H1()*alpi;
//                C == 1;
//                c1 += (CxFInt.AdaptiveIntegrate(dnlim, uplim, 1E-16,1E-8,0)*0.5*H1()*alpi+0.5*(H2(nf)-0.25*pow(H1(),2))*pow(alpi,2)); 
//                C == 2;
//            }
//        }
//        double err;
//        if(iCFlags > 4) {
//            c2=CF*(9.0/16.0-pow(log(C1/2.0/C2)-3.0/4.0+EULER,2))*fpdf*alpi;
//            c3 = -(log(C3/2.0)+EULER)*Split(pid,x,amu)*alpi;
//        }
//        if(C == 1) return c0+c1+c2+c3;
//        auto boundSxF = std::function<double(double)>(std::bind(&Process::SxF,this,pid,x,amu,std::placeholders::_1));
//        Integrate SxFInt(boundSxF);
//        c1 += 0.5*((7.0*ZETA3/2.0-101.0/27.0)*CA*CF+14.0/27.0*CF*nf)*(SxFInt.AdaptiveIntegrate(dnlim, uplim,1E-16,1E-4,0)+log(1-x)*fpdf*alpi*alpi);
//        return c0+c1+c2+c3;
//    } else {
//        throw std::runtime_error("Process: Invalid C order");
//    }
//}
//
//double Process::QConvGSet(int pid, double x, double amu,int nf) {
//    if(C == 0) return 0;
//    else if(C > 0 && C < 3) {
//        double uplim = 1.0;
//        double dnlim = x;
//        double alpi = pdf -> Alpi(amu);
//        auto boundCxF = std::function<double(double)>(std::bind(&Process::CxFQG,this,pid,x,amu,nf,std::placeholders::_1));
//        Integrate CxFInt(boundCxF);
//        double C2CSS = 0;
//        if(scheme == "CSS" && C == 2) {
//            C = 1;
//            C2CSS = 0.5*H1()*CxFInt.AdaptiveIntegrate(dnlim,uplim,1E-16,1E-4,0)*alpi;
//            C = 2;
//        }
//        return CxFInt.AdaptiveIntegrate(dnlim, uplim,1E-16,1E-4,0)-C2CSS;
//    } else {
//        throw std::runtime_error("Process: Invalid C order");
//    }
//}
//
//double Process::QConvGG(int pid, double x, double amu,int nf) {
//    if(C < 2) return 0;
//    else if(C > 3) throw std::runtime_error("Process: Invalid C order");
//    double uplim = 1.0;
//    double dnlim = x;
//    auto boundCxF = std::function<double(double)>(std::bind(&Process::CxFGG2,this,pid,x,amu,nf,std::placeholders::_1));
//    Integrate CxFInt(boundCxF);
//    return CxFInt.AdaptiveIntegrate(dnlim, uplim,1E-16,1E-4,0);
//}
//
//double Process::QConvQQ(int pid, double x, double amu, int nf) {
//    if(C < 2) return 0;
//    else if(C > 3) throw std::runtime_error("Process: Invalid C order");
//    double uplim = 1.0;
//    double dnlim = x;
//    auto boundCxF = std::function<double(double)>(std::bind(&Process::CxFQQB,this,pid,x,amu,nf,std::placeholders::_1));
//    Integrate CxFInt(boundCxF);
//    return CxFInt.AdaptiveIntegrate(dnlim, uplim,1E-16,1E-4,0);
//}
//
//double Process::QConvQQP(int pid, double x, double amu,int nf) {
//    if(C < 2) return 0;
//    else if(C > 3) throw std::runtime_error("Process: Invalid C order");
//    double uplim = 1.0;
//    double dnlim = x;
//    auto boundCxF = std::function<double(double)>(std::bind(&Process::CxFQQP,this,pid,x,amu,nf,std::placeholders::_1));
//    Integrate CxFInt(boundCxF);
//    return CxFInt.AdaptiveIntegrate(dnlim, uplim,1E-16,1E-4,0);
//}
//
//double Process::GConvQ(int pid, double x, double amu,int nf) {
//    if(C == 0) return 0;
//    else if(C > 0 && C < 3) {
//        double fpdf = pdf -> Apdf(pid, x, amu);
//        double alpi = pdf -> Alpi(amu);
//        double uplim = 1.0;
//        double dnlim = x;
//        auto boundCxF = std::function<double(double)>(std::bind(&Process::CxFGQ,this,pid,x,amu,nf,std::placeholders::_1));
//        Integrate CxFInt(boundCxF);
//        return CxFInt.AdaptiveIntegrate(dnlim, uplim,1E-16,1E-4,0);
//    } else {
//        throw std::runtime_error("Process: Invalid C order");
//    }
//}
//
//double Process::GConvG(int pid, double x, double amu, int nf) {
//    double fpdf = pdf -> Apdf(pid, x, amu);
//    double alpi = pdf -> Alpi(amu);
//    if(C == 0) return fpdf;
//    else if(C > 0 && C < 3) {
//        double c0, c1, c2, c3;
//        c0 = fpdf;
//        double uplim = 1.0;
//        double dnlim = x;
//        auto boundCxF = std::function<double(double)>(std::bind(&Process::CxFGG,this,pid,x,amu,nf,std::placeholders::_1));
//        Integrate CxFInt(boundCxF);
//        c1 = CxFInt.AdaptiveIntegrate(dnlim, uplim,1E-16,1E-4,0);
//        if(C == 1) return c0+c1;
//        auto boundSxF = std::function<double(double)>(std::bind(&Process::SxF,this,pid,x,amu,std::placeholders::_1));
//        Integrate SxFInt(boundSxF);
//        c1 += ((-101.0/27.0+3.5*ZETA3)*CA*CA+14.0/27.0*CA*nf)*SxFInt.AdaptiveIntegrate(dnlim, uplim,1E-16,1E-4,0);
//        return c0+c1; 
//    } else {
//        throw std::runtime_error("Process: Invalid C order");
//    }
//}
//
//double Process::GConvG1G(int pid, double x, double amu, int nf) {
//    if(C == 0) return 0;
//    else if(C > 0 && C < 3) {
//        double fpdf = pdf -> Apdf(pid, x, amu);
//        double alpi = pdf -> Alpi(amu);
//        double uplim = 1.0;
//        double dnlim = x;
//        auto boundCxF = std::function<double(double)>(std::bind(&Process::GxFGG,this,pid,x,amu,nf,std::placeholders::_1));
//        Integrate CxFInt(boundCxF);
//        return CxFInt.AdaptiveIntegrate(dnlim, uplim,1E-16,1E-4,0);
//    } else {
//        throw std::runtime_error("Process: Invalid C order");
//    }
//}
//
//double Process::GConvG1Q(int pid, double x, double amu,int nf) {
//    if(C == 0) return 0;
//    else if(C > 0 && C < 3) {
//        double fpdf = pdf -> Apdf(pid, x, amu);
//        double alpi = pdf -> Alpi(amu);
//        double uplim = 1.0;
//        double dnlim = x;
//        auto boundCxF = std::function<double(double)>(std::bind(&Process::GxFGQ,this,pid,x,amu,nf,std::placeholders::_1));
//        Integrate CxFInt(boundCxF);
//        return CxFInt.AdaptiveIntegrate(dnlim, uplim,1E-16,1E-4,0);
//    } else {
//        throw std::runtime_error("Process: Invalid C order");
//    }
//}
//
//double Process::SxF(int pid, double x, double mu, double z){
//    double alpi = pdf -> Alphas(mu)/pi;
//    double fpdf1 = pdf -> Apdf(pid,x/z,mu), fpdf2 = pdf -> Apdf(pid,x,mu);
//    double t1 = fpdf1/z-fpdf2;
//    double t2 = 1.0/(1.0-z);
//
//    return t1*t2*pow(alpi,2);
//}
//
//double Process::CxFQQ(int pid, double x, double mu, int nf, double z){
//    double fpdf = pdf -> Apdf(pid,z,mu);
//    double alpi = pdf -> Alphas(mu)/pi;
//    double y = x/z;
//    int nfEff = pdf -> NFL(mu);
//
//    double t1=1.0/z;
//    double t2=0.5*CF*(1-y);
//    double t3=0;
//    if(C > 1 ){//&& std::abs(y-1) > 1E-16) {
//        t3 = CA*CF*((1.0+y*y)/(1-y)*(-xLi(3,1-y)/2.0+xLi(3,y)-xLi(2,y)*log(y)/2.0-0.5*xLi(2,y)*log(1-y)-1.0/24.0*pow(log(y),3)-0.5*pow(log(1-y),2)*log(y)
//           +1.0/12.0*pi2*log(1-y)-pi2/8)+1.0/(1.0-y)*(-0.25*(11-3*y*y)*ZETA3-1.0/48.0*(-y*y+12*y+11)*pow(log(y),2)-1.0/36.0*(83.0*y*y-36.0*y+29.0)*log(y)+pi2*y/4.0)
//           +(1-y)*(xLi(2,y)/2+0.5*log(1-y)*log(y))+(y+100)/27.0+0.25*y*log(1-y));
//        t3 += CF*nfEff*((1.0+y*y)/(72.0*(1.0-y))*log(y)*(3.0*log(y)+10.0)+(-19.0*y-37.0)/108.0);
//        t3 += CF*CF*((1.0+y*y)/(1.0-y)*(xLi(3,1-y)/2.0-5.0*xLi(3,y)/2.0+0.5*xLi(2,y)*log(1.0-y)+3.0*xLi(2,y)*log(y)/2.0+0.75*log(y)*pow(log(1.0-y),2)+0.25*pow(log(y),2)*log(1-y)
//           -1.0/12.0*pi2*log(1-y)+5*ZETA3/2.0)+(1-y)*(-xLi(2,y)-1.5*log(1-y)*log(y)+2.0*pi2/3.0-29.0/4.0)+1.0/24.0*(1+y)*pow(log(y),3)
//            +1.0/(1.0-y)*(1.0/8.0*(-2*y*y+2*y+3)*pow(log(y),2)+0.25*(17*y*y-13*y+4)*log(y))-y/4.0*log(1-y));
//        t3 += CF*(1/y*(1-y)*(2*y*y-y+2)*(xLi(2,y)/6+1.0/6.0*log(1-y)*log(y)-pi2/36)+1/(216*y)*(1-y)*(136*y*y-143*y+172)-1.0/48.0*(8*y*y+3*y+3)*pow(log(y),2)
//           +1.0/36.0*(32*y*y-30*y+21)*log(y)+1.0/24.0*(1+y)*pow(log(y),3));
//        t3 -= CF*CF/4.0*((2*pi2-18)*(1-y)-(1+y)*log(y));
//        t3 /= 2.0;
//        t2 += t3*alpi;
//    } 
//   
//    return t1*t2*alpi*fpdf;
//}
//
//double Process::CxFQG(int pid, double x, double mu, int nf, double z){
//    double alpi = pdf -> Alphas(mu)/pi;
//    double y = x/z;
//    double fpdf = pdf -> Apdf(pid,z,mu);
//
//    double t1=1.0/z;
//    double t2=0.5*y*(1-y);
//    double t3=0;
//    if(C > 1) {
//        t3 = CA*(-1/(12*y)*(1-y)*(11*y*y-y+2)*xLi(2,1-y)+(2*y*y-2*y+1)*(xLi(3,1-y)/8-xLi(2,1-y)*log(1-y)/8+pow(log(1-y),3)/48)
//           + (2*y*y+2*y+1)*(3*xLi(3,-y)/8+xLi(3,1/(1+y))/4.0-xLi(2,-y)*log(y)/8-pow(log(1+y),3)/24+pow(log(y),2)*log(1+y)/16.0+pi2/48*log(1+y))
//           +0.25*y*(1+y)*xLi(2,-y)+y*xLi(3,y)-0.5*y*xLi(2,1-y)*log(y)-y*xLi(2,y)*log(y)-3.0/8.0*(2*y*y+1)*ZETA3-149*y*y/216.0-(44*y*y-12*y+3)/96*pow(log(y),2)
//           +(68*y*y+6*pi2*y-30*y+21)/72.0*log(y)+pi2*y/24.0+43*y/48.0+43/(108*y)+(2*y+1)/48.0*pow(log(y),3)-0.5*y*log(1-y)*pow(log(y),2)-(1-y)/8.0*y*pow(log(1-y),2)
//           +0.25*y*(1+y)*log(1+y)*log(y)+(3-4*y)/16.0*y*log(1-y)-35.0/48.0);
//        t3 += CF*((2*y*y-2*y+1)*(ZETA3-xLi(3,1-y)/8.0-xLi(3,y)/8.0+xLi(2,1-y)*log(1-y)/8.0+xLi(2,y)*log(y)/8.0-pow(log(1-y),3)/48.0
//           +log(y)*pow(log(1-y),2)/16.0+pow(log(y),2)*log(1-y)/16.0)-3*y*y/8.0-(4*y*y-2*y+1)/96.0*pow(log(y),3)+(-8*y*y+12*y+1)/64.0*pow(log(y),2)
//           +(-8*y*y+23*y+8)/32.0*log(y)+5*pi2/24.0*(1-y)*y+11*y/32.0+(1-y)*y/8.0*pow(log(1-y),2)-0.25*(1-y)*y*log(1-y)*log(y)-(3-4*y)*y/16.0*log(1-y)-9.0/32.0);
//        t3 -= CF/4.0*(y*log(y)+0.5*(1-y*y)+(pi2-8)*y*(1-y));
//        t2 += t3*alpi;
//    }
//    return t1*t2*alpi*fpdf;
//}
//
//double Process::CxFGG(int pid, double x, double mu, int nf, double z){
//    if(C < 2) return 0;
//    double alpi = pdf -> Alphas(mu)/pi;
//    double y = x/z;
//    double fpdf = pdf -> Apdf(pid,z,mu);
//
//    double t1=1.0/z;
//    double t2=CA*CA*(pow(1+y+y*y,2)/(y*(1+y))*(2*xLi(3,y/(1+y))-xLi(3,-y))+(2-17*y-22*y*y-10*y*y*y-12*pow(y,4))/(2*y*(1+y))*ZETA3
//             - (5-y+5*y*y+y*y*y-5*pow(y,4)+pow(y,5))/(y*(1-y)*(1+y))*(xLi(3,y)-ZETA3)+xLi(2,y)*log(y)/(1-y)*(3-y+3*y*y+y*y*y-3*pow(y,4)+pow(y,5))/(y*(1+y))
//             + pow(1+y+y*y,2)/(y*(1+y))*(log(y)*xLi(2,-y)-1.0/3.0*pow(log(1+y),3)+pi2/6.0*log(1+y))
//             + (1-y)/(3*y)*(11-y+11*y*y)*xLi(2,1-y)+y/12.0*log(1-y)-pow(log(y),3)*pow(1+y-y*y,2)/(6*(1-y)*(1+y))
//             + pow(log(y),2)*(pow(1-y+y*y,2)/(2*y*(1-y))*log(1-y)-pow(1+y+y*y,2)/(2*y*(1+y))*log(1+y)+(25-11*y+44*y*y)/24)
//             + log(y)*(pow(1+y+y*y,2)/(y*(1+y))*pow(log(1+y),2)+pow(1-y+y*y,2)/(2*y*(1-y))*pow(log(1-y),2)-(72+773*y+149*y*y+536*y*y*y)/(72*y))
//             + 517.0/27.0-449.0/(27*y)-380*y/27.0+835*y*y/54.0);
//           t2+=CA*nf*((1+y)/12.0*pow(log(y),2)+(13+10*y)/36*log(y)-y*log(1-y)/12.0-83.0/54.0+121/(108*y)+55.0/54.0*y-139.0/108.0*y*y);
//           t2+=CF*nf*((1+y)/12.0*pow(log(y),3)+(3+y)/8.0*pow(log(y),2)+1.5*(1+y)*log(y)-(1-y)/(6*y)*(1-23*y+y*y));
//           t2+=CA*CA*((1+y)/y*log(y)+2*(1-y)/y);
//           t2/=2;
//
//    return t1*t2*pow(alpi,2)*fpdf;
//
//}
//
//double Process::CxFGG2(int pid, double x, double mu, int nf, double z){
//    if(C < 2) return 0;
//    double alpi = pdf -> Alphas(mu)/pi;
//    double y = x/z;
//    double fpdf = pdf -> Apdf(pid,z,mu);
//
//    double t1=1.0/z;
//    double t2=-0.5*y*(1-y+0.5*(1+y)*log(y));
//        
//    return t1*t2*pow(alpi,2)*fpdf;
//
//}
//
//double Process::CxFGQ(int pid, double x, double mu, int nf, double z){
//    double alpi = pdf -> Alphas(mu)/pi;
//    double y = x/z;
//    double fpdf = 0;
//    for(int i = -5; i <= 5; i++){
//        if(i == 0) continue;
//        fpdf += pdf -> Apdf(i,z,mu);
//    }
//
//    double t1=1.0/z;
//    double t2=0.5*CF*y;
//    double t3=0;
//    if(C > 1) {
//        double poly = 1+pow(1+y,2);
//        t3=CF*CF*((2-y)/48.0*pow(log(y),3)-(3*y+4)/32*pow(log(y),2)+5*(y-3)/16*log(y)+1.0/12.0*(1/y+y/2-1)*pow(log(1-y),3)+1.0/16.0*(y+6/y-6)*pow(log(1-y),2)
//          + (5*y/8.0+2/y-2)*log(1-y)+5.0/8.0-13.0/16.0*y);
//        t3+=CF*nf*(poly/(24*y)*pow(log(1-y),2)+(y+5/y-5)/18*log(1-y)-14.0/27.0+14.0/(27.0*y)+13/108.0*y);
//        t3+=CF*CA*(-poly/(2*y)*xLi(3,1/(1+y))+(0.5-5/(2*y)-5.0/4.0*y)*xLi(3,y)-3/(4*y)*poly*xLi(3,-y)
//           +(2-11/(6*y)-0.5*y+y*y/3.0+(-0.5+1.5/y+0.75*y)*log(y))*xLi(2,y)+(0.25*y+poly/(4*y)*log(y))*xLi(2,-y)
//           +poly/(12*y)*pow(log(1+y),3)-1/(24*y)*(poly*(3*pow(log(y),3)+pi2)-6*y*y*log(y))*log(1+y)
//           -poly/(24*y)*pow(log(1-y),3)+1/(48*y)*(6*poly*log(y)-5*y*y-22*(1-y))*pow(log(1-y),2)
//           +1/(72*y)*(-152+152*y-43*y*y+6*(-22+24*y-9*y*y+4*y*y*y)*log(y)+9*poly*pow(log(y),2))*log(1-y)
//           -(1+y/2)/12*pow(log(y),3)+(36+9*y+8*y*y)/48*pow(log(y),2)+(-107.0/24.0-1/y+y/12-11.0/9.0*y*y)*log(y)
//           +(4*ZETA3-503.0/54.0+11.0/36.0*pi2)/y+1007.0/108.0-pi2/3-2.5*ZETA3+y*(pi2/3+2*ZETA3-133.0/108.0)+y*y*(38.0/27.0-pi2/18));
//        t3+=0.75*CF*CF*y+CF*CA/y*((1+y)*log(y)+2*(1-y)-(5+pi2)/4*y*y);
//    }
//    t2 += t3*alpi;
//
//    return t1*t2*alpi*fpdf;
//}
//
//double Process::CxFQQB(int pid, double x, double mu, int nf, double z){
//    if(C < 2) return 0;
//    double alpi = pdf -> Alphas(mu)/pi;
//    double y = x/z;
//    double fpdf = pdf -> Apdf(pid,z,mu);
//
//    double t1=1.0/z;
//    double t2=CF*(CF-0.5*CA)*((1+y*y)/(1+y)*(3*xLi(3,-y)/2+xLi(3,y)+xLi(3,1/(1+y))-xLi(2,-y)*log(y)/2-xLi(2,y)*log(y)/2-pow(log(y),3)/24-pow(log(1+y),3)/6
//             +0.25*log(1+y)*pow(log(y),2)+pi2/12*log(1+y)-3*ZETA3/4)+(1-y)*(xLi(2,y)/2+0.5*log(1-y)*log(y)+15.0/8.0)
//             -0.5*(1+y)*(xLi(2,-y)+log(y)*log(1+y))+pi2/24*(y-3)+(11*y+3)/8*log(y));
//    t2+=CF*(1/(12*y)*(1-y)*(2*y*y-y+2)*(xLi(2,y)+log(1-y)*log(y)-pi2/6)+1/(432*y)*(1-y)*(136*y*y-143*y+172)-(8*y*y+3*y+3)/96*pow(log(y),2)
//        +(32*y*y-30*y+21)/72*log(y)+(1+y)/48*pow(log(y),3));
//
//    return t1*t2*pow(alpi,2)*fpdf;
//}
//
//double Process::CxFQQP(int pid, double x, double mu, int nf, double z){
//    if(C < 2) return 0;
//    double alpi = pdf -> Alphas(mu)/pi;
//    double y = x/z;
//    double fpdf = 0;
//    for(int i = -5; i <= 5; i++){
//        if(std::abs(i) == std::abs(pid) || i == 0) continue;
//        fpdf += pdf -> Apdf(i,z,mu);
//    }
//
//    double t1=1.0/z;
//    double t2=CF*((1-y)/(12*y)*(2*y*y-y+2)*(xLi(2,y)+log(1-y)*log(y)-pi2/6)+(1-y)/(432*y)*(136*y*y-143*y+172)+(1+y)/48*pow(log(y),3)
//            -(8*y*y+3*y+3)/96.0*pow(log(y),2)+(32*y*y-30*y+21)/72*log(y));
//
//    return t1*t2*pow(alpi,2)*fpdf;
//}
//
//double Process::GxFGQ(int pid, double x, double mu, int nf, double z){
//    double alpi = pdf -> Alphas(mu)/pi;
//    double y = x/z;
//    double fpdf = 0;
//    for(int i = -5; i <= 5; i++){
//        if(i == 0) continue;
//        fpdf += pdf -> Apdf(i,z,mu);
//    }
//
//    double t1=1.0/z;
//    double t2=CF*(1-y)/y;
//
//    return t1*t2*fpdf*alpi;
//}
//
//double Process::GxFGG(int pid, double x, double mu, int nf, double z){
//    double alpi = pdf -> Alphas(mu)/pi;
//    double y = x/z;
//    double fpdf = pdf -> Apdf(pid,z,mu);
//
//    double t1=1.0/z;
//    double t2=CA*(1-y)/y;
//
//    return t1*t2*fpdf*alpi;
//}
//
//double Process::SplitSud(int pid, double x, double mu, double qt){
//    switch(PType){
//        case PartType::qq:
//            if(pid==0) return Split(pid,x,mu);
//            else return Split(pid,x,mu)+ASud(mu,qt)*pdf->Apdf(pid,x,mu);
//            break;
//        case PartType::gg:
//            if(pid==0) return Split2(pid,x,mu)+ASud(mu,qt)*pdf->Apdf(pid,x,mu);
//            else return Split2(pid,x,mu);
//            break;
//        case PartType::qg:
//            if(pid==0) return Split2(pid,x,mu);
//            else return Split(pid,x,mu);
//    }
//}
//
//double Process::Split(int pid, double x, double mu) {
//    if(pid==0){
//        auto boundSplitG = std::function<double(double)>(std::bind(&Process::SplitQG,this,pid,x,mu,std::placeholders::_1));
//        Integrate SplitGInt(boundSplitG);
//        return SplitGInt.AdaptiveIntegrate(x, 1.0,1E-16,1E-4,0);
//    } else {
//        auto boundSplitQ = std::function<double(double)>(std::bind(&Process::SplitQQ,this,pid,x,mu,std::placeholders::_1));
//        Integrate SplitQInt(boundSplitQ);
//        return SplitQInt.AdaptiveIntegrate(x, 1.0,1E-16,1E-4,0)-pdf->Apdf(pid,x,mu)*SplitQQ2(x);
//    }
//}
//
//double Process::Split2(int pid, double x, double mu) {
//    if(pid==0){
//        int nf = pdf -> NFL(mu);
//        auto boundSplitG = std::function<double(double)>(std::bind(&Process::SplitGG,this,pid,x,mu,std::placeholders::_1));
//        Integrate SplitGInt(boundSplitG);
//        auto boundSplitG2 = std::function<double(double)>(std::bind(&Process::SplitGG2,this,pid,x,mu,std::placeholders::_1));
//        Integrate SplitGInt2(boundSplitG2);
//        return 6.0*(SplitGInt.AdaptiveIntegrate(x, 1.0,1E-16,1E-4,0)+pdf->Apdf(pid,x,mu)*log(1-x))+SplitGInt2.AdaptiveIntegrate(x,1.0,1E-16,1E-4,0)
//            +2.0*pdf->Apdf(pid,x,mu)*(33.0-2.0*nf)/12.0;
//    } else {
//        auto boundSplitQ = std::function<double(double)>(std::bind(&Process::SplitGQ,this,pid,x,mu,std::placeholders::_1));
//        Integrate SplitQInt(boundSplitQ);
//        return SplitQInt.AdaptiveIntegrate(x, 1.0,1E-16,1E-4,0);
//    }
//}
//
//double Process::SplitQQ(int pid, double x, double mu, double z){
//    double fpdf1 = pdf -> Apdf(pid,x/z,mu), fpdf2 = pdf -> Apdf(pid,x,mu);
//    double t1 = fpdf1/z - fpdf2;
//    double t2 = CF*(1.0+z*z)/(1-z);
//    return t1*t2;
//}
//
//double Process::SplitQQ2(double x) {
//    return CF*(-2.0*log(1-x)-x-0.5*x*x);
//}
//
//double Process::SplitQG(int pid, double x, double mu, double z) {
//    double fpdf = pdf -> Apdf(pid,x/z,mu);
//    double t1 = fpdf/z;
//    double t2 = 0.5*(z*z+pow(1-z,2));
//
//    return t1*t2;
//}
//
//double Process::SplitGG(int pid, double x, double mu, double z) {
//    double fpdf1 = pdf -> Apdf(pid,x/z,mu), fpdf2 = pdf -> Apdf(pid,x,mu);
//    double t1 = fpdf1/z - fpdf2;
//    double t2 = 1.0/(1.0-z);
//    return t1*t2;
//}
//
//double Process::SplitGG2(int pid, double x, double mu, double z) {
//    double fpdf = pdf -> Apdf(pid,x/z,mu);
//    double t1 = fpdf/z;
//    double t2 = 6.0*(1.0/z-2.0+z*(1-z));
//    return t1*t2;
//}
//
//double Process::SplitGQ(int pid, double x, double mu, double z) {
//    double fpdf = pdf -> Apdf(pid,x/z,mu);
//    double t1 = fpdf/z;
//    double t2 = (4.0/3.0)*(1.0+pow(1.0-z,2))/z;
//    return t1*t2;
//}
