#include "ResBos/ResBos2.hh"
#include "ResBos/DeltaSigma.hh"
#include "ResBos/Process.hh"
#include "ResBos/Convolution.hh"
#include "ResBos/Pdf.hh"
#include "ResBos/HoppetInterface.hh"
#include "ResBos/QCDConst.hh"
#include "ResBos/Settings.hh"

namespace ResBos {
    using namespace QCD;
    Registrar DeltaSigma::registrar("delsig",DeltaSigma::Create);

//    // For testing purposes
//    void DeltaSigma::Test() {
//        double x = 0.011398524999;
//        double Q = 91.19;
//        int nf = 5;
//        ConvMap cMap1 = process -> CalcMap(2,-2,x,x,Q);
//        std::cout << "0P0: " << process->pdf->Apdf(2,x,Q)*process->pdf->Apdf(-2,x,Q) << std::endl;
//        std::cout << "1P2: " << C12(nf,cMap1) << std::endl;
//        std::cout << "1P1: " << C11(nf,cMap1) << std::endl;
//        std::cout << "1P0: " << C10(nf,cMap1) << std::endl;
//        std::cout << "2P4: " << C24(nf,cMap1) << std::endl;
//        std::cout << "2P3: " << C23(nf,cMap1) << std::endl;
//        std::cout << "2P2: " << C22(nf,cMap1) << std::endl;
//        std::cout << "2P1: " << C21(nf,cMap1) << std::endl;
//        std::cout << "2P0: " << C20(nf,cMap1) << std::endl;
//    }

    // Initialize the DeltaSigma class;
    DeltaSigma::DeltaSigma(const IO::Settings &s, Process::Process *p) {
        process = p;
        gType = GridType::DelSig;
        SetDeltaSigmaOrder(s.GetSetting<int>("DeltaSigmaOrder"));
        SetMuF(s.GetSetting<double>("muF"));
        SetMuR(s.GetSetting<double>("muR"));
    }

    std::vector<Conv> DeltaSigma::GetNeededConvs() const{
        std::vector<Conv> neededGrids;
        if(GetDeltaSigmaOrder()>0) {
            neededGrids.push_back(Conv::C1);
            neededGrids.push_back(Conv::C1P1);
            if(GetDeltaSigmaOrder()>1) {
                neededGrids.push_back(Conv::C2);
                neededGrids.push_back(Conv::C1P1P1);
                neededGrids.push_back(Conv::C1P2);
            }
        }
        return neededGrids;
    }

    // Driver function to get DeltaSigma piece
    std::vector<double> DeltaSigma::GetCalc(double Q, double qt, double y) {
        std::vector<double> delSig(process->GetChannels()*2,0);

        // Ensure that the rapidity is in a physically allowed region
        if(fabs(y)>GetYMax(Q,qt)) return delSig;

        double x1 = Q/process->ECM()*exp(y); 
        double x2 = Q/process->ECM()*exp(-y); 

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
        std::vector<double> DelSig;
        double dlnQ = 2*log(Q/qt);
        int nf = pdf -> NF(GetMuR()*Q); 
        double lnMuR, lnMuF;
        for(int i  = 0; i < process -> GetChannels(); i++) {
            double q_qb=0, qb_q=0;
            for(auto parton : process -> GetPartons()) {
                // Leading order contribution to DeltaSigma piece
                q_qb += pdf->Apdf(parton.first,x1,GetMuF()*Q)*pdf->Apdf(parton.second,x2,GetMuF()*Q);
                qb_q += pdf->Apdf(parton.first,x2,GetMuF()*Q)*pdf->Apdf(parton.second,x1,GetMuF()*Q);
                if(GetDeltaSigmaOrder() > 0) {
                    ConvMap cMap1 = CalcMap(parton.first,parton.second,x1,x2,GetMuF()*Q),
                            cMap2 = CalcMap(parton.second,parton.first,x1,x2,GetMuF()*Q);

                    // Alpha_s contribution to DeltaSigm piece
                    q_qb += (V12(nf,cMap1)*pow(dlnQ,2)+V11(nf,cMap1)*dlnQ+V10(nf,cMap1))*pdf->Alpi(GetMuR()*Q);
                    qb_q += (V12(nf,cMap2)*pow(dlnQ,2)+V11(nf,cMap2)*dlnQ+V10(nf,cMap2))*pdf->Alpi(GetMuR()*Q);

                    if(GetMuF() != 1 || GetMuR() != 1) {
                        lnMuR = -2*log(GetMuR());
                        lnMuF = -2*log(GetMuF());
                        q_qb += V10log(nf,cMap1,lnMuR,lnMuF)*pdf->Alpi(GetMuR()*Q);
                        qb_q += V10log(nf,cMap2,lnMuR,lnMuF)*pdf->Alpi(GetMuR()*Q);
                    }

                    // Alpha_s^2 contribution to DeltaSigma piece
                    if(GetDeltaSigmaOrder() > 1) {
                        q_qb += (V24(nf,cMap1)*pow(dlnQ,4)
                                +V23(nf,cMap1)*pow(dlnQ,3)
                                +V22(nf,cMap1)*pow(dlnQ,2)
                                +V21(nf,cMap1)*dlnQ
                                +V20(nf,cMap1))*pow(pdf->Alpi(GetMuR()*Q),2);
                        qb_q += (V24(nf,cMap2)*pow(dlnQ,4)
                                +V23(nf,cMap2)*pow(dlnQ,3)
                                +V22(nf,cMap2)*pow(dlnQ,2)
                                +V21(nf,cMap2)*dlnQ
                                +V20(nf,cMap2))*pow(pdf->Alpi(GetMuR()*Q),2);

                        if(GetMuF() != 1 || GetMuR() != 1) {
                            lnMuR = -2*log(GetMuR());
                            lnMuF = -2*log(GetMuF());
                            q_qb += (V22log(nf,cMap1,lnMuR,lnMuF)*pow(dlnQ,2)
                                    +V21log(nf,cMap1,lnMuR,lnMuF)*dlnQ
                                    +V20log(nf,cMap1,lnMuR,lnMuF))*pow(pdf->Alpi(GetMuR()*Q),2);
                            qb_q += (V22log(nf,cMap2,lnMuR,lnMuF)*pow(dlnQ,2)
                                    +V21log(nf,cMap2,lnMuR,lnMuF)*dlnQ
                                    +V20log(nf,cMap2,lnMuR,lnMuF))*pow(pdf->Alpi(GetMuR()*Q),2);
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

            DelSig.push_back(DelSig_1);
            DelSig.push_back(DelSig_2);
        }

        return DelSig;
    }

    typedef ConvValues cv;
    // alpha_s Log^2 DeltaSigma function
    double DeltaSigma::V12(int nf, ConvMap convMap) const {
        return -0.5*GetA1()*convMap[cv::Fi]*convMap[cv::Fj];
    }

    // alpha_s Log DeltaSigma function
    double DeltaSigma::V11(int nf, ConvMap convMap) const {
        return -GetB1(nf)*convMap[cv::Fi]*convMap[cv::Fj]
            - 0.5*(convMap[cv::P1Fi]*convMap[cv::Fj]+convMap[cv::P1Fj]*convMap[cv::Fi]);
    }

    // alpha_s Log^0 DeltaSigma function
    double DeltaSigma::V10(int nf, ConvMap convMap) const {
        return convMap[cv::C1Fi]*convMap[cv::Fj]+convMap[cv::C1Fj]*convMap[cv::Fi];
    }

    // alpha_s^2 Log^4 DeltaSigma function
    double DeltaSigma::V24(int nf, ConvMap convMap) const {
        double A1 = GetA1();

        return 1.0/8.0*pow(A1,2)*convMap[cv::Fi]*convMap[cv::Fj];
    }

    // alpha_s^2 Log^3 DeltaSigma function
    double DeltaSigma::V23(int nf, ConvMap convMap) const {
        double A1 = GetA1();
        double B1 = GetB1(nf);

        return (0.5*A1*B1-1.0/3.0*beta0(nf)*A1)*convMap[cv::Fi]*convMap[cv::Fj]
            + 0.25*A1*(convMap[cv::P1Fi]*convMap[cv::Fj]+convMap[cv::P1Fj]*convMap[cv::Fi]);
    }

    // alpha_s^2 Log^2 DeltaSigma function
    double DeltaSigma::V22(int nf, ConvMap convMap) const {
        double A1 = GetA1();
        double A2 = GetA2(nf);
        double B1 = GetB1(nf);

        return 0.5*(pow(B1,2)-beta0(nf)*B1-A2)*convMap[cv::Fi]*convMap[cv::Fj]
            - 0.5*A1*(convMap[cv::C1Fi]*convMap[cv::Fj]+convMap[cv::C1Fj]*convMap[cv::Fi])
            + 0.25*(2*B1-beta0(nf))*(convMap[cv::P1Fi]*convMap[cv::Fj]+convMap[cv::P1Fj]*convMap[cv::Fi])
            + 0.25*(0.5*convMap[cv::P1P1Fi]*convMap[cv::Fj]+0.5*convMap[cv::P1P1Fj]*convMap[cv::Fi]+convMap[cv::P1Fi]*convMap[cv::P1Fj]);
    }

    // alpha_s^2 Log DeltaSigma function
    double DeltaSigma::V21(int nf, ConvMap convMap) const {
        double A1 = GetA1();
        double A2 = GetA2(nf);
        double B1 = GetB1(nf);
        double B2 = GetB2(nf);

        if(GetScheme() == Scheme::CFG) {
            B2 = B2+beta0(nf)*process->H1();
        }

        return (-2*ZETA3*pow(A1,2)-B2)*convMap[cv::Fi]*convMap[cv::Fj]
            + (beta0(nf)-B1)*(convMap[cv::C1Fi]*convMap[cv::Fj]+convMap[cv::C1Fj]*convMap[cv::Fi])
            - 0.5*(convMap[cv::C1Fi]*convMap[cv::P1Fj]+convMap[cv::C1Fj]*convMap[cv::P1Fi]
                    +convMap[cv::C1P1Fi]*convMap[cv::Fj]+convMap[cv::C1P1Fj]*convMap[cv::Fi])
            - 0.25*(convMap[cv::P2Fi]*convMap[cv::Fj]+convMap[cv::P2Fj]*convMap[cv::Fi]);
    }

    // alpha_s^2 Log^0 DeltaSigma function
    double DeltaSigma::V20(int nf, ConvMap convMap) const {
        double A1 = GetA1();
        double B1 = GetB1(nf);

        double result =
            ZETA3*A1*(-2*B1+4.0/3.0*beta0(nf))*convMap[cv::Fi]*convMap[cv::Fj]
            - ZETA3*A1*(convMap[cv::P1Fi]*convMap[cv::Fj]+convMap[cv::P1Fj]*convMap[cv::Fi])
            + convMap[cv::C1Fi]*convMap[cv::C1Fj]+convMap[cv::C2Fi]*convMap[cv::Fj]+convMap[cv::C2Fj]*convMap[cv::Fi];

        if(process -> GetInitState() == InitialState::gg) result += convMap[cv::G1Fi]*convMap[cv::G1Fj];

        return result;
    }

    // Scale Dependent contributions
    // alpha_s^1 Log^0 DeltaSigma function
    double DeltaSigma::V10log(int nf, ConvMap convMap, double lnMuR, double lnMuF) const {
        return 0.5*lnMuF*(convMap[cv::P1Fi]*convMap[cv::Fj]+convMap[cv::P1Fj]*convMap[cv::Fi]);
    }

    // alpha_s^2 Log^2 DeltaSigma function
    double DeltaSigma::V22log(int nf, ConvMap convMap, double lnMuR, double lnMuF) const {
        double A1 = GetA1();

        return lnMuR*0.5*beta0(nf)*A1*convMap[cv::Fi]*convMap[cv::Fj]
            - lnMuF*6.0/24.0*A1*(convMap[cv::P1Fi]*convMap[cv::Fj]+convMap[cv::P1Fj]*convMap[cv::Fi]);
    }

    // alpha_s^2 Log^1 DeltaSigma function
    double DeltaSigma::V21log(int nf, ConvMap convMap, double lnMuR, double lnMuF) const {
        double B1 = GetB1(nf);

        return lnMuR*beta0(nf)/2*(2*B1*convMap[cv::Fi]*convMap[cv::Fj]+convMap[cv::P1Fi]*convMap[cv::Fj]+convMap[cv::Fi]*convMap[cv::P1Fj])
            - lnMuF/4*(2*B1*(convMap[cv::P1Fi]*convMap[cv::Fj]+convMap[cv::Fi]*convMap[cv::P1Fj])
                    + 2*convMap[cv::P1Fi]*convMap[cv::P1Fj]+convMap[cv::P1P1Fi]*convMap[cv::Fj]+convMap[cv::Fi]*convMap[cv::P1P1Fj]);
    }

    // alpha_s^2 Log^0 DeltaSigma function
    double DeltaSigma::V20log(int nf, ConvMap convMap, double lnMuR, double lnMuF) const {
        return -lnMuR*beta0(nf)*(convMap[cv::C1Fi]*convMap[cv::Fj]+convMap[cv::Fi]*convMap[cv::C1Fj])
            + lnMuF/4*(2*convMap[cv::C1Fi]*convMap[cv::P1Fj]+2*convMap[cv::P1Fi]*convMap[cv::C1Fj]
                    + 2*convMap[cv::C1P1Fi]*convMap[cv::Fj]+2*convMap[cv::Fi]*convMap[cv::C1P1Fj]
                    + convMap[cv::P2Fi]*convMap[cv::Fj]+convMap[cv::Fi]*convMap[cv::P2Fj])
            - lnMuR*lnMuF/2*beta0(nf)*(convMap[cv::P1Fi]*convMap[cv::Fj]+convMap[cv::Fi]*convMap[cv::P1Fj]);
    }
}


