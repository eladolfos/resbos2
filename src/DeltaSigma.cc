#include "DeltaSigma.hh"
#include "Process.hh"
#include "Convolution.hh"
#include "Pdf.hh"
#include "HoppetInterface.hh"
#include "QCDConst.hh"
#include "Settings.hh"

namespace Calc {
    using namespace QCD;

    // For testing purposes
    void DeltaSigma::Test() {
        double x = 0.011398524999;
        double Q = 91.19;
        int nf = 5;
        ConvMap cMap1 = process -> CalcMap(2,-2,x,x,Q);
        std::cout << "0P0: " << process->pdf->Apdf(2,x,Q)*process->pdf->Apdf(-2,x,Q) << std::endl;
        std::cout << "1P2: " << C12(nf,cMap1) << std::endl;
        std::cout << "1P1: " << C11(nf,cMap1) << std::endl;
        std::cout << "1P0: " << C10(nf,cMap1) << std::endl;
        std::cout << "2P4: " << C24(nf,cMap1) << std::endl;
        std::cout << "2P3: " << C23(nf,cMap1) << std::endl;
        std::cout << "2P2: " << C22(nf,cMap1) << std::endl;
        std::cout << "2P1: " << C21(nf,cMap1) << std::endl;
        std::cout << "2P0: " << C20(nf,cMap1) << std::endl;
    }

    // Initialize the DeltaSigma class;
    DeltaSigma::DeltaSigma(Process::Process *p, IO::Settings *s) {
        process = p;
        partons = process -> GetIncoming();
        order = s->GetSetting<int>("DeltaSigmaOrder");
        muF = s->GetSetting<double>("muF");
        muR = s->GetSetting<double>("muR");
    }

    // Driver function to get DeltaSigma piece
    std::vector<double> DeltaSigma::GetDeltaSigma(double Q, double qt, double y) {
        double x1 = Q/process->ECM()*exp(y); 
        double x2 = Q/process->ECM()*exp(-y); 

        std::vector<double> delSig;

        if(x1 > 1 || x2 > 1) {
            return delSig;
        }

        delSig = CalcTerms(x1,x2,Q,qt);
        double coupl = process -> GetCoupling(Q);
        for(int i = 0; i < delSig.size(); i++) delSig[i] *= hbarc2/pow(process->ECM(),2)*coupl;
        return delSig;
    }

    // Calculation of the logarithm dependent terms for DeltaSigma
    std::vector<double> DeltaSigma::CalcTerms(double x1, double x2, double Q, double qt) const {
        double q_qb=0, qb_q=0;
        double dlnQ = 2*log(Q/qt);
        int nf = process -> pdf -> NF(muR*Q); 
        double lnMuR, lnMuF;
        for(auto parton : partons) {
            // Leading order contribution to DeltaSigma piece
            q_qb += process->pdf->Apdf(parton.first,x1,muF*Q)*process->pdf->Apdf(parton.second,x2,muF*Q);
            qb_q += process->pdf->Apdf(parton.first,x2,muF*Q)*process->pdf->Apdf(parton.second,x1,muF*Q);
            if(order > 0) {
                ConvMap cMap1 = process -> CalcMap(parton.first,parton.second,x1,x2,muF*Q),
                        cMap2 = process -> CalcMap(parton.second,parton.first,x1,x2,muF*Q);

                // Alpha_s contribution to DeltaSigm piece
                q_qb += (C12(nf,cMap1)*pow(dlnQ,2)+C11(nf,cMap1)*dlnQ+C10(nf,cMap1))*process->pdf->Alpi(muR*Q);
                qb_q += (C12(nf,cMap2)*pow(dlnQ,2)+C11(nf,cMap2)*dlnQ+C10(nf,cMap2))*process->pdf->Alpi(muR*Q);

                if(muF != 1 || muR != 1) {
                    lnMuR = -2*log(muR);
                    lnMuF = -2*log(muF);
                    q_qb += C10log(nf,cMap1,lnMuR,lnMuF)*process->pdf->Alpi(muR*Q);
                    qb_q += C10log(nf,cMap2,lnMuR,lnMuF)*process->pdf->Alpi(muR*Q);
                }

                // Alpha_s^2 contribution to DeltaSigma piece
                if(order > 1) {
                    q_qb += (C24(nf,cMap1)*pow(dlnQ,4)
                            +C23(nf,cMap1)*pow(dlnQ,3)
                            +C22(nf,cMap1)*pow(dlnQ,2)
                            +C21(nf,cMap1)*dlnQ
                            +C20(nf,cMap1))*pow(process->pdf->Alpi(muR*Q),2);
                    qb_q += (C24(nf,cMap2)*pow(dlnQ,4)
                            +C23(nf,cMap2)*pow(dlnQ,3)
                            +C22(nf,cMap2)*pow(dlnQ,2)
                            +C21(nf,cMap2)*dlnQ
                            +C20(nf,cMap2))*pow(process->pdf->Alpi(muR*Q),2);

                    if(muF != 1 || muR != 1) {
                        lnMuR = -2*log(muR);
                        lnMuF = -2*log(muF);
                        q_qb += (C22log(nf,cMap1,lnMuR,lnMuF)*pow(dlnQ,2)
                                +C21log(nf,cMap1,lnMuR,lnMuF)*dlnQ
                                +C20log(nf,cMap1,lnMuR,lnMuF))*pow(process->pdf->Alpi(muR*Q),2);
                        qb_q += (C22log(nf,cMap2,lnMuR,lnMuF)*pow(dlnQ,2)
                                +C21log(nf,cMap2,lnMuR,lnMuF)*dlnQ
                                +C20log(nf,cMap2,lnMuR,lnMuF))*pow(process->pdf->Alpi(muR*Q),2);
                    }
                }
            }
            if(parton.first == parton.second) {
                q_qb /= 2.0;
                qb_q /= 2.0;
            }
        }

        // Calculate the symmetric and antisymmetric pieces of the DeltaSigma piece
        double DelSig_1 = q_qb+qb_q;
        double DelSig_2 = q_qb-qb_q;

        std::vector<double> DelSig = {DelSig_1,DelSig_2};
        return DelSig;
    }

    typedef ConvValues cv;
    // alpha_s Log^2 DeltaSigma function
    double DeltaSigma::C12(int nf, ConvMap convMap) const {
        return -0.5*process->GetA1c()*convMap[cv::Fi]*convMap[cv::Fj];
    }

    // alpha_s Log DeltaSigma function
    double DeltaSigma::C11(int nf, ConvMap convMap) const {
        return -process->GetB1c(nf)*convMap[cv::Fi]*convMap[cv::Fj]
            - 0.5*(convMap[cv::P1Fi]*convMap[cv::Fj]+convMap[cv::P1Fj]*convMap[cv::Fi]);
    }

    // alpha_s Log^0 DeltaSigma function
    double DeltaSigma::C10(int nf, ConvMap convMap) const {
        return convMap[cv::C1Fi]*convMap[cv::Fj]+convMap[cv::C1Fj]*convMap[cv::Fi];
    }

    // alpha_s^2 Log^4 DeltaSigma function
    double DeltaSigma::C24(int nf, ConvMap convMap) const {
        double A1 = process -> GetA1c();

        return 1.0/8.0*pow(A1,2)*convMap[cv::Fi]*convMap[cv::Fj];
    }

    // alpha_s^2 Log^3 DeltaSigma function
    double DeltaSigma::C23(int nf, ConvMap convMap) const {
        double A1 = process -> GetA1c();
        double B1 = process -> GetB1c(nf);

        return (0.5*A1*B1-1.0/3.0*beta0(nf)*A1)*convMap[cv::Fi]*convMap[cv::Fj]
            + 0.25*A1*(convMap[cv::P1Fi]*convMap[cv::Fj]+convMap[cv::P1Fj]*convMap[cv::Fi]);
    }

    // alpha_s^2 Log^2 DeltaSigma function
    double DeltaSigma::C22(int nf, ConvMap convMap) const {
        double A1 = process -> GetA1c();
        double A2 = process -> GetA2c(nf);
        double B1 = process -> GetB1c(nf);

        return 0.5*(pow(B1,2)-beta0(nf)*B1-A2)*convMap[cv::Fi]*convMap[cv::Fj]
            - 0.5*A1*(convMap[cv::C1Fi]*convMap[cv::Fj]+convMap[cv::C1Fj]*convMap[cv::Fi])
            + 0.25*(2*B1-beta0(nf))*(convMap[cv::P1Fi]*convMap[cv::Fj]+convMap[cv::P1Fj]*convMap[cv::Fi])
            + 0.25*(0.5*convMap[cv::P1P1Fi]*convMap[cv::Fj]+0.5*convMap[cv::P1P1Fj]*convMap[cv::Fi]+convMap[cv::P1Fi]*convMap[cv::P1Fj]);
    }

    // alpha_s^2 Log DeltaSigma function
    double DeltaSigma::C21(int nf, ConvMap convMap) const {
        double A1 = process -> GetA1c();
        double A2 = process -> GetA2c(nf);
        double B1 = process -> GetB1c(nf);
        double B2 = process -> GetB2c(nf);

        if(process -> GetScheme() == Scheme::CFG) {
            B2 = B2+beta0(nf)*process->H1();
        }

        return (-2*ZETA3*pow(A1,2)-B2)*convMap[cv::Fi]*convMap[cv::Fj]
            + (beta0(nf)-B1)*(convMap[cv::C1Fi]*convMap[cv::Fj]+convMap[cv::C1Fj]*convMap[cv::Fi])
            - 0.5*(convMap[cv::C1Fi]*convMap[cv::P1Fj]+convMap[cv::C1Fj]*convMap[cv::P1Fi]
                    +convMap[cv::C1P1Fi]*convMap[cv::Fj]+convMap[cv::C1P1Fj]*convMap[cv::Fi])
            - 0.25*(convMap[cv::P2Fi]*convMap[cv::Fj]+convMap[cv::P2Fj]*convMap[cv::Fi]);
    }

    // alpha_s^2 Log^0 DeltaSigma function
    double DeltaSigma::C20(int nf, ConvMap convMap) const {
        double A1 = process -> GetA1c();
        double B1 = process -> GetB1c(nf);

        double result =
            ZETA3*A1*(-2*B1+4.0/3.0*beta0(nf))*convMap[cv::Fi]*convMap[cv::Fj]
            - ZETA3*A1*(convMap[cv::P1Fi]*convMap[cv::Fj]+convMap[cv::P1Fj]*convMap[cv::Fi])
            + convMap[cv::C1Fi]*convMap[cv::C1Fj]+convMap[cv::C2Fi]*convMap[cv::Fj]+convMap[cv::C2Fj]*convMap[cv::Fi];

        if(process -> GetInitState() == InitialState::gg) result += convMap[cv::G1Fi]*convMap[cv::G1Fj];

        return result;
    }

    // Scale Dependent contributions
    // alpha_s^1 Log^0 DeltaSigma function
    double DeltaSigma::C10log(int nf, ConvMap convMap, double lnMuR, double lnMuF) const {
        return 0.5*lnMuF*(convMap[cv::P1Fi]*convMap[cv::Fj]+convMap[cv::P1Fj]*convMap[cv::Fi]);
    }

    // alpha_s^2 Log^2 DeltaSigma function
    double DeltaSigma::C22log(int nf, ConvMap convMap, double lnMuR, double lnMuF) const {
        double A1 = process -> GetA1c();

        return lnMuR*0.5*beta0(nf)*A1*convMap[cv::Fi]*convMap[cv::Fj]
            - lnMuF*6.0/24.0*A1*(convMap[cv::P1Fi]*convMap[cv::Fj]+convMap[cv::P1Fj]*convMap[cv::Fi]);
    }

    // alpha_s^2 Log^1 DeltaSigma function
    double DeltaSigma::C21log(int nf, ConvMap convMap, double lnMuR, double lnMuF) const {
        double B1 = process -> GetB1c(nf);

        return lnMuR*beta0(nf)/2*(2*B1*convMap[cv::Fi]*convMap[cv::Fj]+convMap[cv::P1Fi]*convMap[cv::Fj]+convMap[cv::Fi]*convMap[cv::P1Fj])
            - lnMuF/4*(2*B1*(convMap[cv::P1Fi]*convMap[cv::Fj]+convMap[cv::Fi]*convMap[cv::P1Fj])
                    + 2*convMap[cv::P1Fi]*convMap[cv::P1Fj]+convMap[cv::P1P1Fi]*convMap[cv::Fj]+convMap[cv::Fi]*convMap[cv::P1P1Fj]);
    }

    // alpha_s^2 Log^0 DeltaSigma function
    double DeltaSigma::C20log(int nf, ConvMap convMap, double lnMuR, double lnMuF) const {
        return -lnMuR*beta0(nf)*(convMap[cv::C1Fi]*convMap[cv::Fj]+convMap[cv::Fi]*convMap[cv::C1Fj])
            + lnMuF/4*(2*convMap[cv::C1Fi]*convMap[cv::P1Fj]+2*convMap[cv::P1Fi]*convMap[cv::C1Fj]
                    + 2*convMap[cv::C1P1Fi]*convMap[cv::Fj]+2*convMap[cv::Fi]*convMap[cv::C1P1Fj]
                    + convMap[cv::P2Fi]*convMap[cv::Fj]+convMap[cv::Fi]*convMap[cv::P2Fj])
            - lnMuR*lnMuF/2*beta0(nf)*(convMap[cv::P1Fi]*convMap[cv::Fj]+convMap[cv::Fi]*convMap[cv::P1Fj]);
    }
}

