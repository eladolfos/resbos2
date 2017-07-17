#include "Process.hh"
#include "QCDConst.hh"
#include "Pdf.hh"
#include "HoppetInterface.hh"
#include "Convolution.hh"
#include "Settings.hh"

namespace Process {
    using namespace QCD;

    void Process::Initialize(IO::Settings *s) {
        std::string schemeStr = s -> GetSetting<std::string>("Scheme");
        if(schemeStr.compare("CSS") == 0) scheme = Scheme::CSS;
        else if(schemeStr.compare("CFG") == 0) scheme = Scheme::CFG;
        else throw std::runtime_error("Process: Invalid scheme choice. Valid options are CSS or CFG");
        ecm = s -> GetSetting<double>("ECM");
        std::string beamStr = s -> GetSetting<std::string>("Beam");
        if(beamStr.compare("ppb") == 0) beam = Beam::ppb;
        else if(beamStr.compare("pp") == 0) beam = Beam::pp;
        else throw std::runtime_error("Process: Invalid beam choice. Check manual for valid options.");
        SetInitState();

        // Initialize Masses
        mt = s -> GetSetting<double>("mt");
        mh = s -> GetSetting<double>("mh");

        // Initialize C values for scale dependence
        C1 = s->GetSetting<double>("C1")*QCD::B0;
        C2 = s->GetSetting<double>("C2");
        C3 = s->GetSetting<double>("C3")*QCD::B0;

        // Initialize A and B coefficients
        A2c.resize(3); A3c.resize(3); B1c.resize(3); B2c.resize(3); B3c.resize(3);
        A2.resize(3); A3.resize(3); B1.resize(3); B2.resize(3); B3.resize(3);
        if(initState == InitialState::qq) A1c = A1 = CF;
        else if(initState == InitialState::gg) A1c = A1 = CA;
        else throw std::runtime_error("Process: Currently only qq and gg initial states are supported");
        // Canonical Values
        for(int i = 0; i < 3; i++) {
            int nf = i+3;
            double K = (67.0/18.0 - M_PI*M_PI/6.0)*CA-5.0/9.0*nf;
            double gamma;
            if(initState == InitialState::qq) {
                gamma = (-3+24*M_PI*M_PI/6.0-48*ZETA3)*CF*CF+(-17.0/3.0-88.0/3.0*M_PI*M_PI/6.0+24*ZETA3)*CF*CA+(2.0/3.0+16.0/3.0*M_PI*M_PI/6.0)*CF*nf;
                B1c[i] = CF*(-3.0/2.0);
                B3c[i] = (7358.86-721.516*nf+20.5951*nf*nf)/pow(4.0,3)-(beta1(nf)*H1()+2*beta0(nf)*(H2(nf)-0.5*H1()*H1()));
            } else if(initState == InitialState::gg) {
                gamma = (-64.0/3.0-24*ZETA3)*CA*CA+16.0/3.0*CA*nf+4*CF*nf;
                B1c[i] = -2*beta0(nf);
                B3c[i] = (35134.6-7311.10*nf+293.017*nf*nf-(836+184*nf-14.2222*nf*nf)*log(mt*mt/(mh*mh)))/pow(4.0,3)
                    -(beta1(nf)*H1()+2*beta0(nf)*(H2(nf)-0.5*H1()*H1()));
            } else {
                throw std::runtime_error("Process: Currently only qq and gg initial states are supported");
            }
            A2c[i] = 0.5*K*A1c;
            A3c[i] = A1c*(CF*nf*0.5*(ZETA3-55.0/48.0)-nf*nf/108.0+CA*CA*(11*ZETA3/24.0+11*pow(M_PI,4)/720.0-67.0*M_PI*M_PI/216.0+245.0/96.0)
                   + CA*nf*(-7.0*ZETA3/12.0+5.0*M_PI*M_PI/108.0-209.0/432.0));
            B2c[i] = gamma/16.0+beta0(nf)*A1c*M_PI*M_PI/6.0;

            // Adjust B2 and B3 based on the scheme choice
            if(scheme==Scheme::CSS) {
                B2c[i] += beta0(nf)*H1();
                B3c[i] += beta1(nf)*H1()+2*beta0(nf)*(H2(nf)-0.5*H1()*H1());
            }

            // Scale Dependent Values
            double logB0C1 = log(B0/C1), logB0C2C1 = 2*log(B0*C2/C1);
            A2[i] = A2c[i] - 2*A1c*beta0(nf)*logB0C1;
            A3[i] = A3c[i] + 4*pow(beta0(nf)*logB0C1,2)*A1c-2*logB0C1*(beta1(nf)*A1c+2*beta0(nf)*A2c[i]);
            B1[i] = B1c[i] - A1c*logB0C2C1;
            B2[i] = B2c[i] - A2c[i]*logB0C2C1 + 2*beta0(nf)*(A1c*pow(logB0C1,2)+log(C2)*(B1c[i]-A1c*log(C2)));
            B3[i] = B3c[i] - A3c[i]*logB0C2C1 + 2*beta1(nf)*(A1c*pow(logB0C1,2)+log(C2)*(B1c[i]-A1c*log(C2)))
                           -4.0/3.0*pow(beta0(nf),2)*(2*A1c*pow(logB0C1,3)+pow(log(C2),2)*(2*A1c*log(C2)-3*B1c[i]))
                           +4*beta0(nf)*(A2c[i]*pow(logB0C1,2)+log(C2)*(B2c[i]-A2c[i]*log(C2)));
        }
    }

    double Process::GetYMax(double Q, double qt) {
        double t1 = ecm*ecm;
        double t2 = sqrt(qt*qt+Q*Q);
        double t3 = 2*ecm*t2;

        return acosh(t1/t3);
    }

    double Process::GetConvolution(int pid, double x, double Q, Conv c) {
        return conv -> GetConv(pid,x,Q,c);
    }

    typedef ConvValues cv;
    ConvMap Process::CalcMap(int pid1, int pid2, double x1, double x2, double Q) {
        ConvMap convMap;
        convMap[cv::Fi] = pdf -> Apdf(pid1,x1,Q);
        convMap[cv::Fj] = pdf -> Apdf(pid2,x2,Q);
        convMap[cv::P1Fi] = hoppet -> GetConvolution(pid1,x1,Q,1);
        convMap[cv::P1Fj] = hoppet -> GetConvolution(pid2,x2,Q,1);
        convMap[cv::P2Fi] = hoppet -> GetConvolution(pid1,x1,Q,2);
        convMap[cv::P2Fj] = hoppet -> GetConvolution(pid2,x2,Q,2);
        convMap[cv::P3Fi] = hoppet -> GetConvolution(pid1,x1,Q,3);
        convMap[cv::P3Fj] = hoppet -> GetConvolution(pid2,x2,Q,3);
        convMap[cv::P1P1Fi] = hoppet -> GetConvolution(pid1,x1,Q,1,1);
        convMap[cv::P1P1Fj] = hoppet -> GetConvolution(pid2,x2,Q,1,1);
        convMap[cv::P1P2Fi] = hoppet -> GetConvolution(pid1,x1,Q,1,2);
        convMap[cv::P1P2Fj] = hoppet -> GetConvolution(pid2,x2,Q,1,2);
        convMap[cv::P2P1Fi] = hoppet -> GetConvolution(pid1,x1,Q,2,1);
        convMap[cv::P2P1Fj] = hoppet -> GetConvolution(pid2,x2,Q,2,1);
        convMap[cv::P1P1P1Fi] = hoppet -> GetConvolution(pid1,x1,Q,1,1,1);
        convMap[cv::P1P1P1Fj] = hoppet -> GetConvolution(pid2,x2,Q,1,1,1);
        convMap[cv::C1Fi] = GetConvolution(pid1,x1,Q,Conv::C1);
        convMap[cv::C1Fj] = GetConvolution(pid2,x2,Q,Conv::C1);
        convMap[cv::C1P1Fi] = GetConvolution(pid1,x1,Q,Conv::C1P1);
        convMap[cv::C1P1Fj] = GetConvolution(pid2,x2,Q,Conv::C1P1);
        convMap[cv::C1P2Fi] = GetConvolution(pid1,x1,Q,Conv::C1P2);
        convMap[cv::C1P2Fj] = GetConvolution(pid2,x2,Q,Conv::C1P2);
        convMap[cv::C1P1P1Fi] = GetConvolution(pid1,x1,Q,Conv::C1P1P1);
        convMap[cv::C1P1P1Fj] = GetConvolution(pid2,x2,Q,Conv::C1P1P1);
        convMap[cv::C2Fi] = GetConvolution(pid1,x1,Q,Conv::C2);
        convMap[cv::C2Fj] = GetConvolution(pid2,x2,Q,Conv::C2);
        convMap[cv::C2P1Fi] = GetConvolution(pid1,x1,Q,Conv::C2P1);
        convMap[cv::C2P1Fj] = GetConvolution(pid2,x2,Q,Conv::C2P1);
        if(initState == InitialState::gg) {
            convMap[cv::G1Fi] = GetConvolution(0,x1,Q,Conv::G1);
            convMap[cv::G1Fj] = GetConvolution(0,x2,Q,Conv::G1);
            convMap[cv::G1P1Fi] = GetConvolution(0,x1,Q,Conv::G1P1);
            convMap[cv::G1P1Fj] = GetConvolution(0,x2,Q,Conv::G1P1);
        }

        if(scheme == Scheme::CFG) {
            int nf = pdf -> NF(Q);

            convMap[cv::C1Fi] += 0.5*H1()*convMap[cv::Fi];
            convMap[cv::C1Fj] += 0.5*H1()*convMap[cv::Fj];
            convMap[cv::C1P1Fi] += 0.5*H1()*convMap[cv::P1Fi];
            convMap[cv::C1P1Fj] += 0.5*H1()*convMap[cv::P1Fj];
            convMap[cv::C1P2Fi] += 0.5*H1()*convMap[cv::P2Fi];
            convMap[cv::C1P2Fj] += 0.5*H1()*convMap[cv::P2Fj];
            convMap[cv::C1P1P1Fi] += 0.5*H1()*convMap[cv::P1P1Fi];
            convMap[cv::C1P1P1Fj] += 0.5*H1()*convMap[cv::P1P1Fj];
            convMap[cv::C2Fi] += 0.5*H1()*convMap[cv::C1Fi]+0.5*(H2(nf)-0.5*pow(H1(),2))*convMap[cv::Fi];
            convMap[cv::C2Fj] += 0.5*H1()*convMap[cv::C1Fj]+0.5*(H2(nf)-0.5*pow(H1(),2))*convMap[cv::Fj];
            convMap[cv::C2P1Fi] += 0.5*H1()*convMap[cv::C1P1Fi]+0.5*(H2(nf)-0.5*pow(H1(),2))*convMap[cv::P1Fi];
            convMap[cv::C2P1Fj] += 0.5*H1()*convMap[cv::C1P1Fj]+0.5*(H2(nf)-0.5*pow(H1(),2))*convMap[cv::P1Fj];
        }

        return convMap;
    }

    double Process::H(const int order, const double Q) { 
        if(order == 0) return 1;
        else if(order == 1) return 1+pdf->Alpi(Q)*H1();
        else if(order == 2) return 1+pdf->Alpi(Q)*(H1()+pdf->Alpi(Q)*H2(Q));
    }

    double ZU::H1() { 
        return CF*(pi2/2.0-4); 
    }

    double ZU::H2(const double Q) {
        int nf = pdf -> NF(Q);
        return CF*CA*(59*ZETA3/18.0-1535/192.0+215*pi2/216.0-pow(pi2,2)/240.0)+0.25*CF*CF*(-15*ZETA3+511.0/16.0-67*pi2/12.0+17*pow(pi2,2)/45.0)
            +CF*nf/864.0*(192*ZETA3+1143-152*pi2);
    }

    Partons ZU::GetIncoming() {
        Partons partons;
        partons.push_back(std::make_pair(2,-2));
        partons.push_back(std::make_pair(4,-4));
        return partons;
    }

    double ZD::H1() { 
        return CF*(pi2/2.0-4); 
    }

    double ZD::H2(const double Q) {
        int nf = pdf -> NF(Q);
        return CF*CA*(59*ZETA3/18.0-1535/192.0+215*pi2/216.0-pow(pi2,2)/240.0)+0.25*CF*CF*(-15*ZETA3+511.0/16.0-67*pi2/12.0+17*pow(pi2,2)/45.0)
            +CF*nf/864.0*(192*ZETA3+1143-152*pi2);
    }

    Partons ZD::GetIncoming() {
        Partons partons;
        partons.push_back(std::make_pair(1,-1));
        partons.push_back(std::make_pair(3,-3));
        partons.push_back(std::make_pair(5,-5));
        return partons;
    }

    double DYTot::H1() { 
        return CF*(pi2/2.0-4); 
    }

    double DYTot::H2(const double Q) {
        int nf = pdf -> NF(Q);
        return CF*CA*(59*ZETA3/18.0-1535/192.0+215*pi2/216.0-pow(pi2,2)/240.0)+0.25*CF*CF*(-15*ZETA3+511.0/16.0-67*pi2/12.0+17*pow(pi2,2)/45.0)
            +CF*nf/864.0*(192*ZETA3+1143-152*pi2);
    }
    Partons DYTot::GetIncoming() {
        Partons partons;
        partons.push_back(std::make_pair(2,-2));
        partons.push_back(std::make_pair(4,-4));
        partons.push_back(std::make_pair(1,-1));
        partons.push_back(std::make_pair(3,-3));
        partons.push_back(std::make_pair(5,-5));
        return partons;
    }

    double H0::GetCoupling(double Q) {
        int nf = pdf -> NF(Q);
        double zBeta0=4*beta0(nf);
        double zBeta1=16*beta1(nf);
        double alpi = pdf -> Alpi(Q);
        double GMU = 1.1663787E-5;
        double hcoupl = sqrt(2.0)*GMU*M_PI/576.0;
        return hcoupl*pow(alpi*Q,2);
    }

    double H0::H1() { 
        return CA*pi2/2.0+Ch();
    }

    double H0::H2(const double Q) {
        mQ = 172;
        double LQ = 2*log(Q/mQ);
        int nf = pdf -> NF(Q);
        return CA*CA*(3187.0/288.0+7.0/8.0*LQ+157.0/72.0*pi2+13.0/144.0*pi2*pi2-55.0/18.0*ZETA3)+CA*CF*(-145.0/24.0-11.0/8.0*LQ-3.0/4.0*pi2)
            +9.0/4.0*CF*CF-5.0/96.0*CA-1.0/12.0*CF-CA*nf*(287.0/144.0+5.0/36.0*pi2+4.0/9.0*ZETA3)+CF*nf*(-41.0/24.0+0.5*LQ+ZETA3);
    }

    Partons H0::GetIncoming() {
        Partons partons;
        partons.push_back(std::make_pair(0,0));
        return partons;
    }

}
