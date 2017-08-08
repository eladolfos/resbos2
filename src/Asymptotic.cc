#include "Asymptotic.hh"
#include "Process.hh"
#include "Settings.hh"
#include "Convolution.hh"
#include "Pdf.hh"
#include "HoppetInterface.hh"
#include "QCDConst.hh"

namespace Calc {
    using namespace QCD;

    // For testing purposes
    void Asymptotic::Test() {
        double x = 0.011398524999;
        double Q = 91.19;
        int nf = 5;
        ConvMap cMap1 = process -> CalcMap(2,-2,x,x,Q);
        std::cout << "1C1: " << C11(nf,cMap1) << std::endl;
        std::cout << "1C0: " << C10(nf,cMap1) << std::endl;
        std::cout << "2C3: " << C23(nf,cMap1) << std::endl;
        std::cout << "2C2: " << C22(nf,cMap1) << std::endl;
        std::cout << "2C1: " << C21(nf,cMap1) << std::endl;
        std::cout << "2C0: " << C20(nf,cMap1) << std::endl;
        std::cout << "3C5: " << C35(nf,cMap1) << std::endl;
        std::cout << "3C4: " << C34(nf,cMap1) << std::endl;
        std::cout << "3C3: " << C33(nf,cMap1) << std::endl;
        std::cout << "3C2: " << C32(nf,cMap1) << std::endl;
        std::cout << "3C1: " << C31(nf,cMap1) << std::endl;
        std::cout << "3C0: " << C30(nf,Q,cMap1) << std::endl;


        double y = 0;
        for(int i = 0; i < 100; i++) {
            double qt = exp(0.1*i);
            std::vector<double> asym = GetAsymptoticAlphas3(Q, qt, y);
            std::cout << std::fixed << std::setprecision(6) << 0.1*i << "  " << qt << "  " << asym[0] << std::endl;
        }
    }

    std::function<double(double*,double)> Asymptotic::GetXSect() {
        auto func = [this](double *x, double wgt) {return XSect(x,wgt); };
        return func;
    }

    std::mutex asymMutex;
    double Asymptotic::XSect(double *x, double wgt) {
        std::vector<double> Point(5);
        std::vector<TLorentzVector> momenta;
        double PSwt = process -> ps.Wresph(x,2.5,Point,momenta);
        double Q = Point[0], qt = Point[1], y = Point[2];
        if(2.4 < std::abs(y)) return 0;
        if(momenta[1].Pt() < 20 || momenta[2].Pt() < 20) return 0;
        if(fabs(momenta[1].Rapidity()) > 2.4 || fabs(momenta[2].Rapidity()) > 2.4) return 0;
        if(PSwt == 0) return 0;
        std::vector<double> asym = GetAsymptotic(Q,qt,y);
        std::vector<double> MEPoint = {Q, Point[3], Point[4]};
        double MEwt = process -> ME(MEPoint,asym);
        if(process -> WriteHist()) {
            process -> FillHist(1,qt,MEwt*PSwt*wgt);
        }

        return MEwt*PSwt;
    }

    // Driver function to get Asymptotic piece only at alpha_s^3(A Log + B)
    std::vector<double> Asymptotic::GetAsymptoticAlphas3(double Q, double qt, double y) {
        std::vector<double> asym = {0.0, 0.0};

        // Ensure that the rapidity is in a physically allowed region
        if(fabs(y)>process -> GetYMax(Q,qt)) return asym;

        double x1 = Q/process->ECM()*exp(y); 
        double x2 = Q/process->ECM()*exp(-y); 

        if(x1 > 1 || x2 > 1) {
            return asym;
        }

        asym = CalcTermsAlphas3(x1,x2,Q,qt);
        for(int i = 0; i < asym.size(); i++) asym[i] *= process->pdf->Alpi(muR*Q);
        return asym;
    }

    // Code to obtain alpha_s^3 (A Log + B) piece needed for testing
    std::vector<double> Asymptotic::CalcTermsAlphas3(double x1, double x2, double Q, double qt) const {
        double q_qb=0, qb_q=0;
        double dlnQ = 2*log(Q/qt);
        int nf = process -> pdf -> NF(muR*Q); 
        double lnMuR, lnMuF;
        for(auto parton : partons) {
            ConvMap cMap1 = process -> CalcMap(parton.first,parton.second,x1,x2,muF*Q),
                    cMap2 = process -> CalcMap(parton.second,parton.first,x1,x2,muF*Q);

            q_qb += (C31(nf,cMap1)*dlnQ
                    +C30(nf,Q,cMap1))*pow(process->pdf->Alpi(muR*Q),2);
            qb_q += (C31(nf,cMap2)*dlnQ
                    +C30(nf,Q,cMap2))*pow(process->pdf->Alpi(muR*Q),2);
            if(parton.first == parton.second) {
                q_qb /= 2.0;
                qb_q /= 2.0;
            }

        }

        // Calculate the symmetric and antisymmetric pieces of the asymptotic piece
        double Asym_1 = q_qb+qb_q;
        double Asym_2 = q_qb-qb_q;

        std::vector<double> Asym = {Asym_1,Asym_2};
        return Asym;
    }

    // Initialize the asymptotic class;
    Asymptotic::Asymptotic(Process::Process *p, IO::Settings* s) {
        process = p;
        partons = process -> GetIncoming();
        order = s->GetSetting<int>("AsymOrder");
        muF = s->GetSetting<double>("muF");
        muR = s->GetSetting<double>("muR");
    }

    // Driver function to get Asymptotic piece
    std::vector<double> Asymptotic::GetAsymptotic(double Q, double qt, double y) {
        std::vector<double> asym(process->GetChannels()*2,0);

        // Ensure that the rapidity is in a physically allowed region
        if(fabs(y)>process -> GetYMax(Q,qt)) return asym;

        double x1 = Q/process->ECM()*exp(y); 
        double x2 = Q/process->ECM()*exp(-y); 

        if(x1 > 1 || x2 > 1) {
            return asym;
        }

        asym = CalcTerms(x1,x2,Q,qt);
        double coupl = process -> GetCoupling(Q);
        for(int i = 0; i < asym.size(); i++) asym[i] *= hbarc2*process->pdf->Alpi(muR*Q)/qt/pow(process->ECM(),2)*coupl;
        return asym;
    }

    std::vector<double> Asymptotic::CalcTerms(double x1, double x2, double Q, double qt) const {
        double dlnQ = 2*log(Q/qt);
        int nf = process -> pdf -> NF(muR*Q); 
        double lnMuR, lnMuF;
        std::vector<double> Asym;
        for(int i = 0; i < process -> GetChannels(); i++) {
            double q_qb=0, qb_q=0;
            for(auto parton : process -> GetIncoming(i)) {
                ConvMap cMap1 = process -> CalcMap(parton.first,parton.second,x1,x2,muF*Q),
                        cMap2 = process -> CalcMap(parton.second,parton.first,x1,x2,muF*Q);

                // Alpha_s contribution to asymptotic piece
                q_qb += (C11(nf,cMap1)*dlnQ+C10(nf,cMap1));
                qb_q += (C11(nf,cMap2)*dlnQ+C10(nf,cMap2));

                // Alpha_s^2 contribution to asymptotic piece
                if(order > 1) {
                    q_qb += (C23(nf,cMap1)*pow(dlnQ,3)
                            +C22(nf,cMap1)*pow(dlnQ,2)
                            +C21(nf,cMap1)*dlnQ
                            +C20(nf,cMap1))*process->pdf->Alpi(muR*Q);
                    qb_q += (C23(nf,cMap2)*pow(dlnQ,3)
                            +C22(nf,cMap2)*pow(dlnQ,2)
                            +C21(nf,cMap2)*dlnQ
                            +C20(nf,cMap2))*process->pdf->Alpi(muR*Q);

                    if(muF != 1 || muR != 1) {
                        lnMuR = -2*log(muR);
                        lnMuF = -2*log(muF);
                        q_qb += (C21log(nf,cMap1,lnMuR,lnMuF)*dlnQ
                                +C20log(nf,cMap1,lnMuR,lnMuF))*process->pdf->Alpi(muR*Q);
                        qb_q += (C21log(nf,cMap2,lnMuR,lnMuF)*dlnQ
                                +C20log(nf,cMap2,lnMuR,lnMuF))*process->pdf->Alpi(muR*Q);
                    }

                    // Alpha_s^3 contribution to asymptotic piece
                    if(order > 2) {
                        q_qb += (C35(nf,cMap1)*pow(dlnQ,5)
                                +C34(nf,cMap1)*pow(dlnQ,4)
                                +C33(nf,cMap1)*pow(dlnQ,3)
                                +C32(nf,cMap1)*pow(dlnQ,2)
                                +C31(nf,cMap1)*dlnQ
                                +C30(nf,Q,cMap1))*pow(process->pdf->Alpi(muR*Q),2);
                        qb_q += (C35(nf,cMap2)*pow(dlnQ,5)
                                +C34(nf,cMap2)*pow(dlnQ,4)
                                +C33(nf,cMap2)*pow(dlnQ,3)
                                +C32(nf,cMap2)*pow(dlnQ,2)
                                +C31(nf,cMap2)*dlnQ
                                +C30(nf,Q,cMap2))*pow(process->pdf->Alpi(muR*Q),2);
                        if(muF != 1 || muR != 1) {
                            q_qb += (C33log(nf,cMap1,lnMuR,lnMuF)*pow(dlnQ,3) 
                                    +C32log(nf,cMap1,lnMuR,lnMuF)*pow(dlnQ,2)
                                    +C31log(nf,cMap1,lnMuR,lnMuF)*dlnQ
                                    +C30log(nf,cMap1,lnMuR,lnMuF))*pow(process->pdf->Alpi(muR*Q),2);
                            qb_q += (C33log(nf,cMap2,lnMuR,lnMuF)*pow(dlnQ,3)
                                    +C32log(nf,cMap2,lnMuR,lnMuF)*pow(dlnQ,2)
                                    +C31log(nf,cMap2,lnMuR,lnMuF)*dlnQ
                                    +C30log(nf,cMap2,lnMuR,lnMuF))*pow(process->pdf->Alpi(muR*Q),2);
                        }
                    }
                }
                if(parton.first == parton.second) {
                    q_qb /= 2.0;
                    qb_q /= 2.0;
                }

            }

            // Calculate the symmetric and antisymmetric pieces of the asymptotic piece
            Asym.push_back(q_qb+qb_q);
            Asym.push_back(q_qb-qb_q);
        }

        return Asym;
    }
            
    typedef ConvValues cv;
    // alpha_s Log Asymptotic function
    double Asymptotic::C11(int nf, ConvMap convMap) const {
        return 2*process->GetA1c()*convMap[cv::Fi]*convMap[cv::Fj];
    }

    // alpha_s Log^0 Asymptotic function
    double Asymptotic::C10(int nf, ConvMap convMap) const {
        return 2*process->GetB1c(nf)*convMap[cv::Fi]*convMap[cv::Fj]
             + convMap[cv::P1Fi]*convMap[cv::Fj]+convMap[cv::P1Fj]*convMap[cv::Fi];
    }

    // alpha_s^2 Log^3 Asymptotic function
    double Asymptotic::C23(int nf, ConvMap convMap) const {
        return -pow(process->GetA1c(),2)*convMap[cv::Fi]*convMap[cv::Fj];
    }

    // alpha_s^2 Log^2 Asymptotic function
    double Asymptotic::C22(int nf, ConvMap convMap) const {
        double A1 = process -> GetA1c();

        return A1*(-3*process->GetB1c(nf)+2*beta0(nf))*convMap[cv::Fi]*convMap[cv::Fj]
             - 1.5*A1*(convMap[cv::P1Fi]*convMap[cv::Fj]+convMap[cv::P1Fj]*convMap[cv::Fi]);
    }

    // alpha_s^2 Log Asymptotic function
    double Asymptotic::C21(int nf, ConvMap convMap) const {
        double A1 = process -> GetA1c();
        double B1 = process -> GetB1c(nf);
        double A2 = process -> GetA2c(nf);

        return 2*A1*(convMap[cv::Fi]*convMap[cv::C1Fj]+convMap[cv::Fj]*convMap[cv::C1Fi])
             + 2*(-pow(B1,2)+beta0(nf)*B1+A2)*convMap[cv::Fi]*convMap[cv::Fj]
             + (beta0(nf)-2*B1)*(convMap[cv::Fi]*convMap[cv::P1Fj]+convMap[cv::Fj]*convMap[cv::P1Fi])
             - convMap[cv::P1Fi]*convMap[cv::P1Fj]-0.5*(convMap[cv::P1P1Fi]*convMap[cv::Fj]+convMap[cv::P1P1Fj]*convMap[cv::Fi]);
    }

    // alpha_s^2 Log^0 Asymptotic function
    double Asymptotic::C20(int nf, ConvMap convMap) const {
        double A1 = process -> GetA1c();
        double B1 = process -> GetB1c(nf);
        double A2 = process -> GetA2c(nf);
        double B2 = process -> GetB2c(nf);

        if(process -> GetScheme() == Scheme::CFG) {
            B2 = B2+beta0(nf)*process->H1();
        }

        return (4*ZETA3*pow(A1,2)+2*B2)*convMap[cv::Fi]*convMap[cv::Fj]
             + 2*(B1-beta0(nf))*(convMap[cv::C1Fi]*convMap[cv::Fj]+convMap[cv::C1Fj]*convMap[cv::Fi])
             + convMap[cv::C1Fi]*convMap[cv::P1Fj]+convMap[cv::C1Fj]*convMap[cv::P1Fi]
             + convMap[cv::C1P1Fi]*convMap[cv::Fj]+convMap[cv::C1P1Fj]*convMap[cv::Fi]
             + 0.5*(convMap[cv::P2Fi]*convMap[cv::Fj]+convMap[cv::P2Fj]*convMap[cv::Fi]);
    }

    // alpha_s^3 Log^5 Asymptotic function
    double Asymptotic::C35(int nf, ConvMap convMap) const {
        return 0.25*pow(process->GetA1c(),3)*convMap[cv::Fi]*convMap[cv::Fj];
    }

    // alpha_s^3 Log^4 Asymptotic function
    double Asymptotic::C34(int nf, ConvMap convMap) const {
        double A1 = process -> GetA1c();
        double B1 = process -> GetB1c(nf);

        return (5.0/4.0*B1-5.0/3.0*beta0(nf))*pow(A1,2)*convMap[cv::Fi]*convMap[cv::Fj]
             + 5.0/8.0*pow(A1,2)*(convMap[cv::P1Fi]*convMap[cv::Fj]+convMap[cv::P1Fj]*convMap[cv::Fi]);
    }


    // alpha_s^3 Log^3 Asymptotic function
    double Asymptotic::C33(int nf, ConvMap convMap) const {
        double A1 = process -> GetA1c();
        double A2 = process -> GetA2c(nf);
        double B1 = process -> GetB1c(nf);

        return (-2*A2*A1+2*A1*pow(B1,2)-14.0/3.0*beta0(nf)*A1*B1+2*pow(beta0(nf),2)*A1)*convMap[cv::Fi]*convMap[cv::Fj]
             - pow(A1,2)*(convMap[cv::C1Fi]*convMap[cv::Fj]+convMap[cv::C1Fj]*convMap[cv::Fi])
             + (2*A1*B1-7.0*beta0(nf)*A1/3.0)*(convMap[cv::P1Fi]*convMap[cv::Fj]+convMap[cv::P1Fj]*convMap[cv::Fi])
             + A1*(convMap[cv::P1Fi]*convMap[cv::P1Fj]+0.5*convMap[cv::P1P1Fi]*convMap[cv::Fj]+0.5*convMap[cv::P1P1Fj]*convMap[cv::Fi]);
    }

    // alpha_s^3 Log^2 Asymptotic function
    double Asymptotic::C32(int nf, ConvMap convMap) const {
        double A1 = process -> GetA1c(); 
        double A2 = process -> GetA2c(nf); 
        double B1 = process -> GetB1c(nf); 
        double B2 = process -> GetB2c(nf); 

        if(process -> GetScheme() == Scheme::CFG) {
            B2 = B2+beta0(nf)*process->H1();
        }

        return (-3*B1*A2-3*A1*B2-10*ZETA3*pow(A1,3)+2*beta1(nf)*A1-3*beta0(nf)*pow(B1,2)+pow(B1,3)+2*pow(beta0(nf),2)*B1+4*beta0(nf)*A2)*convMap[cv::Fi]*convMap[cv::Fj]
             + (3.0/2.0*pow(B1,2)-3*beta0(nf)*B1-3.0/2.0*A2+pow(beta0(nf),2))*(convMap[cv::P1Fi]*convMap[cv::Fj]+convMap[cv::P1Fj]*convMap[cv::Fi])
             - 3.0/4.0*A1*(convMap[cv::P2Fi]*convMap[cv::Fj]+convMap[cv::P2Fj]*convMap[cv::Fi])
             + (5*beta0(nf)*A1-3*A1*B1)*(convMap[cv::C1Fi]*convMap[cv::Fj]+convMap[cv::C1Fj]*convMap[cv::Fi])
             - 3.0/2.0*A1*(convMap[cv::C1P1Fi]*convMap[cv::Fj]+convMap[cv::C1P1Fj]*convMap[cv::Fi]
                     +convMap[cv::C1Fi]*convMap[cv::P1Fj]+convMap[cv::C1Fj]*convMap[cv::P1Fi])
             + 3.0/2.0*(B1-beta0(nf))*(convMap[cv::P1Fi]*convMap[cv::P1Fj]+0.5*(convMap[cv::P1P1Fi]*convMap[cv::Fj]+convMap[cv::P1P1Fj]*convMap[cv::Fi]))
             + 1.0/8.0*(convMap[cv::P1P1P1Fi]*convMap[cv::Fj]+convMap[cv::P1P1P1Fj]*convMap[cv::Fi]
                     +3*convMap[cv::P1P1Fi]*convMap[cv::P1Fj]+3*convMap[cv::P1P1Fj]*convMap[cv::P1Fi]);
    }

    // alpha_s^3 Log Asymptotic function
    double Asymptotic::C31(int nf, ConvMap convMap) const {
        double A1 = process -> GetA1c();
        double A2 = process -> GetA2c(nf); 
        double A3 = process -> GetA3c(nf); 
        double B1 = process -> GetB1c(nf); 
        double B2 = process -> GetB2c(nf); 

        if(process -> GetScheme() == Scheme::CFG) {
            B2 = B2+beta0(nf)*process->H1();
        }
       
        double C31Result = (-4*B1*B2-20*ZETA3*pow(A1,2)*B1+80*beta0(nf)/3*ZETA3*pow(A1,2)+2*beta1(nf)*B1+4*beta0(nf)*B2+2*A3)*convMap[cv::Fi]*convMap[cv::Fj]
             - (10*ZETA3*pow(A1,2)+2*B2-beta1(nf))*(convMap[cv::P1Fi]*convMap[cv::Fj]+convMap[cv::P1Fj]*convMap[cv::Fi])
             - 0.25*(convMap[cv::P2P1Fi]*convMap[cv::Fj]+convMap[cv::P2P1Fj]*convMap[cv::Fi]+convMap[cv::P1P2Fi]*convMap[cv::Fj]+convMap[cv::P1P2Fj]*convMap[cv::Fi])
             - 0.5*(convMap[cv::P2Fi]*convMap[cv::P1Fj]+convMap[cv::P2Fj]*convMap[cv::P1Fi])
             + (beta0(nf)-B1)*(convMap[cv::P2Fi]*convMap[cv::Fj]+convMap[cv::P2Fj]*convMap[cv::Fi])
             + (6*beta0(nf)*B1-2*pow(B1,2)+2*A2-4*pow(beta0(nf),2))*(convMap[cv::C1Fi]*convMap[cv::Fj]+convMap[cv::C1Fj]*convMap[cv::Fi])
             + (3*beta0(nf)-2*B1)*(convMap[cv::C1P1Fi]*convMap[cv::Fj]+convMap[cv::C1P1Fj]*convMap[cv::Fi]
                     +convMap[cv::C1Fi]*convMap[cv::P1Fj]+convMap[cv::C1Fj]*convMap[cv::P1Fi])
             + 2*A1*(convMap[cv::C2Fi]*convMap[cv::Fj]+convMap[cv::C2Fj]*convMap[cv::Fi]+convMap[cv::C1Fi]*convMap[cv::C1Fj])
             - (convMap[cv::C1P1Fi]*convMap[cv::P1Fj]+convMap[cv::C1P1Fj]*convMap[cv::P1Fi])
             - 0.5*(convMap[cv::C1Fi]*convMap[cv::P1P1Fj]+convMap[cv::C1Fj]*convMap[cv::P1P1Fi]
                     +convMap[cv::C1P1P1Fi]*convMap[cv::Fj]+convMap[cv::C1P1P1Fj]*convMap[cv::Fi]);
        if(process -> GetInitState() == InitialState::gg) C31Result += 2*A1*convMap[cv::G1Fi]*convMap[cv::G1Fj];

        return C31Result;
    }

    // alpha_s^3 Log^0 Asymptotic function
    double Asymptotic::C30(int nf, double Q, ConvMap convMap) const {
        double A1 = process -> GetA1c();
        double A2 = process -> GetA2c(nf); 
        double A3 = process -> GetA3c(nf); 
        double B1 = process -> GetB1c(nf); 
        double B2 = process -> GetB2c(nf); 
        double B3 = process -> GetB3c(nf); 

        if(process -> GetScheme() == Scheme::CFG) {
            B2 = B2+beta0(nf)*process->H1();
            B3 = B3+beta1(nf)*process->H1()+2*beta0(nf)*(process->H2(Q)-0.5*pow(process->H1(),2));
        }

        double C30Result =
             (8*ZETA3*A1*A2-12*ZETA5*pow(A1,3)-8*ZETA3*A1*pow(B1,2)+56*beta0(nf)/3*ZETA3*A1*B1-8*ZETA3*pow(beta0(nf),2)*A1+2*B3)*convMap[cv::Fi]*convMap[cv::Fj]
             + (28*beta0(nf)/3*ZETA3*A1-8*ZETA3*A1*B1)*(convMap[cv::P1Fi]*convMap[cv::Fj]+convMap[cv::P1Fj]*convMap[cv::Fi])
             - 2*ZETA3*A1*(convMap[cv::P1P1Fi]*convMap[cv::Fj]+convMap[cv::P1P1Fj]*convMap[cv::Fi]+2*convMap[cv::P1Fi]*convMap[cv::P1Fj])
             + (4*ZETA3*pow(A1,2)+2*B2-2*beta1(nf))*(convMap[cv::C1Fi]*convMap[cv::Fj]+convMap[cv::C1Fj]*convMap[cv::Fi])
             + 0.5*(convMap[cv::C1Fi]*convMap[cv::P2Fj]+convMap[cv::C1Fj]*convMap[cv::P2Fi]+convMap[cv::C1P2Fi]*convMap[cv::Fj]+convMap[cv::C1P2Fj]*convMap[cv::Fi])
             + (2*B1-4*beta0(nf))*(convMap[cv::C2Fi]*convMap[cv::Fj]+convMap[cv::C2Fj]*convMap[cv::Fi])
             + (convMap[cv::C2P1Fi]*convMap[cv::Fj]+convMap[cv::C2P1Fj]*convMap[cv::Fi]+convMap[cv::C2Fi]*convMap[cv::P1Fj]+convMap[cv::C2Fj]*convMap[cv::P1Fi]);
             + (2*B1-4*beta0(nf))*(convMap[cv::C1Fi]*convMap[cv::C1Fj])
             + (convMap[cv::C1P1Fi]*convMap[cv::C1Fj]+convMap[cv::C1P1Fj]*convMap[cv::C1Fi])
             + 0.25*(convMap[cv::P3Fi]*convMap[cv::Fj]+convMap[cv::P3Fj]*convMap[cv::Fi]);
    
        if(process -> GetInitState() == InitialState::gg) C30Result += (2*B1-4*beta0(nf))*convMap[cv::G1Fi]*convMap[cv::G1Fj]
                                                                    + (convMap[cv::G1P1Fi]*convMap[cv::G1Fj]+convMap[cv::G1P1Fj]*convMap[cv::G1Fi]);

        return C30Result;
              
    }

    // alpha_s^2 log Asymptotic muF and muR dependence
    double Asymptotic::C21log(int nf, ConvMap convMap, double lnMuR, double lnMuF) const {
        double A1 = process -> GetA1c();

        return -2*A1*beta0(nf)*convMap[cv::Fi]*convMap[cv::Fj]*lnMuR+lnMuF*A1*(convMap[cv::P1Fi]*convMap[cv::Fj]+convMap[cv::P1Fj]*convMap[cv::Fi]);
    }

    // alpha_s^2 log^0 Asymptotic muF and muR dependence
    double Asymptotic::C20log(int nf, ConvMap convMap, double lnMuR, double lnMuF) const {
        double B1 = process -> GetB1c(nf);

        return lnMuR*(-2*B1*beta0(nf)*convMap[cv::Fi]*convMap[cv::Fj]-beta0(nf)*(convMap[cv::P1Fi]*convMap[cv::Fj]+convMap[cv::P1Fj]*convMap[cv::Fi]))
             + lnMuF*(B1*(convMap[cv::P1Fi]*convMap[cv::Fj]+convMap[cv::P1Fj]*convMap[cv::Fi])+convMap[cv::P1Fi]*convMap[cv::P1Fj]
                     +0.5*(convMap[cv::P1P1Fi]*convMap[cv::Fj]+convMap[cv::P1P1Fj]*convMap[cv::Fi]));
    }

    // alpha_s^3 log^3 Asymptotic muF and muR dependence
    double Asymptotic::C33log(int nf, ConvMap convMap, double lnMuR, double lnMuF) const {
        double A1 = process -> GetA1c();

        return pow(A1,2)*(lnMuR*2*beta0(nf)*convMap[cv::Fi]*convMap[cv::Fj]
                        - 0.5*lnMuF*(convMap[cv::P1Fi]*convMap[cv::Fj]+convMap[cv::P1Fj]*convMap[cv::Fi]));
    }

    // alpha_s^3 log^2 Asymptotic muF and muR dependence
    double Asymptotic::C32log(int nf, ConvMap convMap, double lnMuR, double lnMuF) const {
        double A1 = process -> GetA1c();
        double B1 = process -> GetB1c(nf);

        return A1*(lnMuR*((6*B1*beta0(nf)-4*pow(beta0(nf),2))*convMap[cv::Fi]*convMap[cv::Fj]
                         +3*beta0(nf)*(convMap[cv::P1Fi]*convMap[cv::Fj]+convMap[cv::P1Fj]*convMap[cv::Fi]))
                 + lnMuF*((beta0(nf)-3.0/2.0*B1)*(convMap[cv::P1Fi]*convMap[cv::Fj]+convMap[cv::P1Fj]*convMap[cv::Fi])
                         -3.0/2.0*(convMap[cv::P1Fi]*convMap[cv::P1Fj]+0.5*convMap[cv::P1P1Fi]*convMap[cv::Fj]+0.5*convMap[cv::P1P1Fj]*convMap[cv::Fi])));
    }

    // alpha_s^3 log Asymptotic muF and muR dependence
    double Asymptotic::C31log(int nf, ConvMap convMap, double lnMuR, double lnMuF) const {

    }

    // alpha_s^3 log^0 Asymptotic muF and muR dependence
    double Asymptotic::C30log(int nf, ConvMap convMap, double lnMuR, double lnMuF) const {

    }

}
