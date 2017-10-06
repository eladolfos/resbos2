#include "Process.hh"
#include "Pdf.hh"
#include "HoppetInterface.hh"
#include "Convolution.hh"
#include "Settings.hh"
#include "Variations.hh"

#include "TCanvas.h"

namespace Process {
    using namespace QCD;

    bool Process::FindGrids(IO::Settings* s) {

    }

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
                B3c[i] += beta1(nf)*H1()+2*beta0(nf)*(H2(mh)-0.5*H1()*H1());
            }

//            // Scale Dependent Values
//            double logB0C1 = log(B0/C1), logB0C2C1 = 2*log(B0*C2/C1);
//            A2[i] = A2c[i] - 2*A1c*beta0(nf)*logB0C1;
//            A3[i] = A3c[i] + 4*pow(beta0(nf)*logB0C1,2)*A1c-2*logB0C1*(beta1(nf)*A1c+2*beta0(nf)*A2c[i]);
//            B1[i] = B1c[i] - A1c*logB0C2C1;
//            B2[i] = B2c[i] - A2c[i]*logB0C2C1 + 2*beta0(nf)*(A1c*pow(logB0C1,2)+log(C2)*(B1c[i]-A1c*log(C2)));
//            B3[i] = B3c[i] - A3c[i]*logB0C2C1 + 2*beta1(nf)*(A1c*pow(logB0C1,2)+log(C2)*(B1c[i]-A1c*log(C2)))
//                -4.0/3.0*pow(beta0(nf),2)*(2*A1c*pow(logB0C1,3)+pow(log(C2),2)*(2*A1c*log(C2)-3*B1c[i]))
//                +4*beta0(nf)*(A2c[i]*pow(logB0C1,2)+log(C2)*(B2c[i]-A2c[i]*log(C2)));
        }
        // Process specific setups for couplings, phase space, etc.
        Setup(s);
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

    Partons ZU::GetIncoming(int i) {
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

    Partons ZD::GetIncoming(int i) {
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
    Partons DYTot::GetIncoming(int i) {
        Partons partons;
        if(i == 0) {
            partons.push_back(std::make_pair(2,-2));
            partons.push_back(std::make_pair(4,-4));
        } else if(i == 1) {
            partons.push_back(std::make_pair(1,-1));
            partons.push_back(std::make_pair(3,-3));
            partons.push_back(std::make_pair(5,-5));
        }
        return partons;
    }

    void DYTot::Setup(IO::Settings *s) {
        mz = s -> GetSetting<double>("MZ");
        mw = s -> GetSetting<double>("MW");
        double cws = mw*mw/mz/mz;
        double sws = 1 - cws;
        double aem = sqrt(2.0)*mw*mw*GMU*sws/M_PI;
        double acoupl=2.0*M_PI*aem;
        double zcoupl=M_PI*aem/sws/cws;
        double wcoupl=sqrt(2.0)*mw*mw*GMU/2.0;

        ps.SetECM(ecm);
        ps.SetNPrimaryPart(2);
        ps.SetIMonte(2);
        ps.SetIQt(0);
        std::vector<double> Mass = {mz,0,0};
        ps.SetMass(Mass);
        ps.SetQRange(s -> GetSetting<double>("Qmin"), s -> GetSetting<double>("Qmax"));
        ps.SetQtRange(s -> GetSetting<double>("Qtmin"), s -> GetSetting<double>("Qtmax"));
        double sw2_eff=1-mw*mw/(mz*mz);
        double gvu=2*(0.5)-4*2.0/3.0*sw2_eff;
        double gvd=2*(-0.5)-4*(-1.0/3.0)*sw2_eff;
        double gvl=2*(-0.5)-4*(-1.0)*sw2_eff;
        double gau=-1;
        double gad=1.0;
        double gal=1.0;
        gvu=gvu/2.0; 
        gvd=gvd/2.0;
        gvl=gvl/2.0;
        gau=gau/2.0;
        gad=gad/2.0;
        gal=gal/2.0;

        double FAC = sqrt(zcoupl);
        double FAC_A = sqrt(2.0*acoupl)/2.0;

        double EL_Z = (gvl-gal)*FAC/2.0;
        double ER_Z = (gvl+gal)*FAC/2.0;

        double QL_Z1 = (gvu-gau)*FAC/2.0; 
        double QR_Z1 = (gvu+gau)*FAC/2.0;
        double QL_Z2 = (gvd-gad)*FAC/2.0;
        double QR_Z2 = (gvd+gad)*FAC/2.0;

        double QL_A1 = (2.0/3.0)*FAC_A;
        double QR_A1 = (2.0/3.0)*FAC_A;
        double QL_A2 = (-1.0/3.0)*FAC_A;
        double QR_A2 = (-1.0/3.0)*FAC_A;
        double EL_A = -1.0*FAC_A;
        double ER_A = -1.0*FAC_A;

        // 0 corresponds to up-type quarks, 1 corresponds to down-type quarks
        CAA_E[0] = ( QL_A1*QL_A1 + QR_A1*QR_A1 )*( EL_A*EL_A + ER_A*ER_A ); 
        CAA_O[0] = ( QL_A1*QL_A1 - QR_A1*QR_A1 )*( EL_A*EL_A - ER_A*ER_A );
        CZZ_E[0] = ( QL_Z1*QL_Z1 + QR_Z1*QR_Z1 )*( EL_Z*EL_Z + ER_Z*ER_Z );
        CZZ_O[0] = ( QL_Z1*QL_Z1 - QR_Z1*QR_Z1 )*( EL_Z*EL_Z - ER_Z*ER_Z );
        CZA_E[0] = ( QL_Z1*QL_A1 + QR_Z1*QR_A1 )*( EL_Z*EL_A + ER_Z*ER_A );
        CZA_O[0] = ( QL_Z1*QL_A1 - QR_Z1*QR_A1 )*( EL_Z*EL_A - ER_Z*ER_A );
        CAA_E[1] = ( QL_A2*QL_A2 + QR_A2*QR_A2 )*( EL_A*EL_A + ER_A*ER_A );
        CAA_O[1] = ( QL_A2*QL_A2 - QR_A2*QR_A2 )*( EL_A*EL_A - ER_A*ER_A );
        CZZ_E[1] = ( QL_Z2*QL_Z2 + QR_Z2*QR_Z2 )*( EL_Z*EL_Z + ER_Z*ER_Z );
        CZZ_O[1] = ( QL_Z2*QL_Z2 - QR_Z2*QR_Z2 )*( EL_Z*EL_Z - ER_Z*ER_Z );
        CZA_E[1] = ( QL_Z2*QL_A2 + QR_Z2*QR_A2 )*( EL_Z*EL_A + ER_Z*ER_A );
        CZA_O[1] = ( QL_Z2*QL_A2 - QR_Z2*QR_A2 )*( EL_Z*EL_A - ER_Z*ER_A );
    }

    double DYTot::ME(std::vector<double> point, std::vector<double> wgt) {
        const double EW_ALFA = 1.0/137.0359895;
        double Q_V = point[0], gamZ = 2.5;
        double Propagator = pow(Q_V*Q_V-mz*mz,2)+pow(Q_V,4)*pow(gamZ/mz,2);

        double ZZ_PROP = pow(Q_V,4)/Propagator;
        double AA_PROP = 1.0;
        double ZA_PROP = Q_V*Q_V*(Q_V*Q_V-mz*mz)/Propagator;

        double ALFA_Q2 = 1.0/132.3572536;
        ZA_PROP = ZA_PROP*(ALFA_Q2/EW_ALFA);
        AA_PROP = AA_PROP*pow(ALFA_Q2/EW_ALFA,2);

        double SigS[2] = {wgt[0],wgt[2]};
        double SigA[2] = {wgt[1],wgt[3]};
        double the_sta = point[1];

        double ANGFUNC_ODD[2], ANGFUNC_EVEN[2];
        ANGFUNC_EVEN[0] = (1.0 + pow(cos(the_sta),2))*(SigS[0]);
        ANGFUNC_ODD[0] = (2.0*cos(the_sta))*(SigA[0]);
        ANGFUNC_EVEN[1] = (1.0 + pow(cos(the_sta),2))*(SigS[1]);
        ANGFUNC_ODD[1] = (2.0*cos(the_sta))*(SigA[1]);

        double COEFF_EVEN[2];
        COEFF_EVEN[0] = AA_PROP*CAA_E[0] + 2.0*ZA_PROP*CZA_E[0] + ZZ_PROP*CZZ_E[0];
        COEFF_EVEN[1] = AA_PROP*CAA_E[1] + 2.0*ZA_PROP*CZA_E[1] + ZZ_PROP*CZZ_E[1];
        double COEFF_ODD[2];
        COEFF_ODD[0] = AA_PROP*CAA_O[0] + 2.0*ZA_PROP*CZA_O[0] + ZZ_PROP*CZZ_O[0];
        COEFF_ODD[1] = AA_PROP*CAA_O[1] + 2.0*ZA_PROP*CZA_O[1] + ZZ_PROP*CZZ_O[1];

        double FACTOR=2.0*(M_PI/3.0)*(4.0*2.0);

        return FACTOR*(( COEFF_EVEN[0]*ANGFUNC_EVEN[0] + COEFF_ODD[0]*ANGFUNC_ODD[0])+
                ( COEFF_EVEN[1]*ANGFUNC_EVEN[1] + COEFF_ODD[1]*ANGFUNC_ODD[1]));
    }

    void DYTot::InitHist() {
        f = new TFile("resbos.root","RECREATE");
        const int nBins = 43;
        const double bins[nBins+1] = { 0,   2, 4,   6, 8,10,12,14,16,18,
                                      20,22.5,25,27.5,30,33,36,39,42,45,
                                      48,  51,54,  57,61,65,70,75,80,85,
                                      95, 105,125,150,175,200,250,300,350,400,
                                      470,550,650,900};
        const int nBinsPhiStar = 36;
        const double binsPhiStar[nBinsPhiStar+1] = {0.000,0.004,0.008,0.012,0.016,0.020,0.024,0.029,0.034,0.039,
                                                    0.045,0.051,0.057,0.064,0.072,0.081,0.091,0.102,0.114,0.128,
                                                    0.145,0.165,0.189,0.219,0.258,0.312,0.391,0.524,0.695,0.918,
                                                    1.153,1.496,1.947,2.522,3.277,  5.0, 10.0};

        const int nAngularBins = 23;
        const double angularBins[nAngularBins+1] = {  0.0,  2.5,  5.0,  8.0, 11.4, 14.9, 18.5, 22.0, 25.5, 29.0,
                                                     32.6, 36.4, 40.4, 44.9, 50.2, 56.4, 63.9, 73.4, 85.4,105.0,
                                                    132.0,173.0,253.0,600.0};
    
        qtHistResum = new TH1D("qtCentral","qtCentral",nBins,bins);
        phiStarHistResum = new TH1D("phiStarCentral","phiStarCentral",nBinsPhiStar,binsPhiStar);
        qtHistAsym = new TH1D("","",nBins,bins);
        qtHistAngular = new TH1D("qtCentralAngle","",nAngularBins,angularBins);
        A0HistAngular = new TH1D("A0CentralAngle","",nAngularBins,angularBins);
        A1HistAngular = new TH1D("A1CentralAngle","",nAngularBins,angularBins);
        A2HistAngular = new TH1D("A2CentralAngle","",nAngularBins,angularBins);
        A3HistAngular = new TH1D("A3CentralAngle","",nAngularBins,angularBins);
        A4HistAngular = new TH1D("A4CentralAngle","",nAngularBins,angularBins);
        A5HistAngular = new TH1D("A5CentralAngle","",nAngularBins,angularBins);
        A6HistAngular = new TH1D("A6CentralAngle","",nAngularBins,angularBins);
        A7HistAngular = new TH1D("A7CentralAngle","",nAngularBins,angularBins);
        bHist = new TH1D("","",1000,0,600);
        for(int i = 0; i < variations.size(); i++) {
            std::string title = "qt"+variations[i]->GetPostfix();
            TH1D* qtVar = new TH1D(title.c_str(),"",nBins,bins);
            varHist.push_back(qtVar);
        }
        writeHist = false;

        return;
    }

    void DYTot::FillHist(int iHist, double var, double wgt) {
        if(iHist == 0) qtHistResum -> Fill(var,wgt);
        else if(iHist == 1) qtHistAsym -> Fill(var,wgt);
        else if(iHist == 2) bHist -> Fill(var,wgt);
        else if(iHist == 3) phiStarHistResum -> Fill(var,wgt);
        else if(iHist > 3) varHist[iHist-4] -> Fill(var,wgt);
    }

    void DYTot::FinalizeHist(double scale) {
        qtHistResum -> Scale(1.0/scale);
        phiStarHistResum -> Scale(1.0/scale);
        qtHistAsym -> Scale(1.0/scale);
        //for(int i = 0; i < varHist.size(); i++) varHist[i] -> Scale(1.0/scale);
        bHist -> Scale(1.0/scale);
        for(int i = 1; i <= qtHistResum -> GetNbinsX(); i++) {
            qtHistResum -> SetBinContent(i,qtHistResum -> GetBinContent(i)/qtHistResum -> GetBinWidth(i));
            //qtHistAsym -> SetBinContent(i,qtHistAsym -> GetBinContent(i)/qtHistAsym -> GetBinWidth(i));
            //for(int j = 0; j < varHist.size(); j++) varHist[j] -> SetBinContent(i,varHist[j] -> GetBinContent(i)/varHist[j] -> GetBinWidth(i));
            //std::cout << qtHistResum -> GetBinCenter(i) << "  " << qtHistResum -> GetBinContent(i) << "  " << varHist[0] -> GetBinContent(i) << std::endl;
        }
        for(int i = 1; i <= phiStarHistResum -> GetNbinsX(); i++) {
            phiStarHistResum -> SetBinContent(i,phiStarHistResum -> GetBinContent(i)/phiStarHistResum -> GetBinWidth(i));
        }
        for(int i = 1; i <= bHist -> GetNbinsX(); i++) {
            bHist -> SetBinContent(i,bHist -> GetBinContent(i)/bHist -> GetBinWidth(i));
        }
        TCanvas *c = new TCanvas();
//        c -> SetLogx();
        bHist -> Draw();
        c -> SaveAs("bSpace.eps");
        f -> Write();
    }

    double WP::H1() { 
        return CF*(pi2/2.0-4); 
    }

    double WP::H2(const double Q) {
        int nf = pdf -> NF(Q);
        return CF*CA*(59*ZETA3/18.0-1535/192.0+215*pi2/216.0-pow(pi2,2)/240.0)+0.25*CF*CF*(-15*ZETA3+511.0/16.0-67*pi2/12.0+17*pow(pi2,2)/45.0)
            +CF*nf/864.0*(192*ZETA3+1143-152*pi2);
    }

    Partons WP::GetIncoming(int i) {
        Partons partons;
        partons.push_back(std::make_pair(2,-1));
        partons.push_back(std::make_pair(2,-3));
        partons.push_back(std::make_pair(2,-5));
        partons.push_back(std::make_pair(4,-1));
        partons.push_back(std::make_pair(4,-3));
        partons.push_back(std::make_pair(4,-5));
        return partons;
    }

    double WM::H1() { 
        return CF*(pi2/2.0-4); 
    }

    double WM::H2(const double Q) {
        int nf = pdf -> NF(Q);
        return CF*CA*(59*ZETA3/18.0-1535/192.0+215*pi2/216.0-pow(pi2,2)/240.0)+0.25*CF*CF*(-15*ZETA3+511.0/16.0-67*pi2/12.0+17*pow(pi2,2)/45.0)
            +CF*nf/864.0*(192*ZETA3+1143-152*pi2);
    }

    Partons WM::GetIncoming(int i) {
        Partons partons;
        partons.push_back(std::make_pair(1,-2));
        partons.push_back(std::make_pair(3,-2));
        partons.push_back(std::make_pair(5,-2));
        partons.push_back(std::make_pair(1,-4));
        partons.push_back(std::make_pair(3,-4));
        partons.push_back(std::make_pair(5,-4));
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

    Partons H0::GetIncoming(int i) {
        Partons partons;
        partons.push_back(std::make_pair(0,0));
        return partons;
    }

}
