#include "DeltaSigma.hh"
#include "Process.hh"
#include "Convolution.hh"
#include "Pdf.hh"
#include "HoppetInterface.hh"
#include "QCDConst.hh"

namespace Calc {
    using namespace QCD;

    // Initialize the asymptotic class;
    DeltaSigma::DeltaSigma(Process::Process *p) {
        process = p;
        partons = process -> GetIncoming();
        order = process -> GetDeltaSigmaOrder();
        scale = process -> GetDeltaSigmaScale();
    }

    // Driver function to get Asymptotic piece
    std::vector<double> DeltaSigma::GetDeltaSigma(double Q, double qt, double y) {
        double x1 = Q/process->ECM()*exp(y); 
        double x2 = Q/process->ECM()*exp(-y); 

        std::vector<double> delSig;

        if(x1 > 1 || x2 > 1) {
            return delSig;
        }

        double logQ = 2*log(scale*Q/qt);
        delSig = CalcTerms(x1,x2,logQ);
        double coupl = process -> GetCoupling(Q);
// NEED TO CHANGE!!
// for(int i = 0; i < asym.size(); i++) asym[i] *= hbarc2*process->pdf->Alpi(scale*Q)/qt/pow(process->ECM(),2)*coupl;
        return delSig;
    }

    std::vector<double> DeltaSigma::CalcTerms(double x1, double x2, double Q) const {

    }
            
    typedef ConvValues cv;
    // alpha_s Log^2 DeltaSigma function
    double DeltaSigma::C12(int nf, ConvMap convMap) const {
        return -0.5*process->GetA1()*convMap[cv::Fi]*convMap[cv::Fj];
    }

    // alpha_s Log DeltaSigma function
    double DeltaSigma::C11(int nf, ConvMap convMap) const {
        return -process->GetB1(nf)*convMap[cv::Fi]*convMap[cv::Fj]
             - 0.5*(convMap[cv::P1Fi]*convMap[cv::Fj]+convMap[cv::P1Fj]*convMap[cv::Fi]);
    }

    // alpha_s Log^0 DeltaSigma function
    double DeltaSigma::C10(int nf, ConvMap convMap) const {
        return convMap[cv::C1Fi]*convMap[cv::Fj]+convMap[cv::C1Fj]*convMap[cv::Fi];
    }

    // alpha_s^2 Log^4 DeltaSigma function
    double DeltaSigma::C24(int nf, ConvMap convMap) const {
        double A1 = process -> GetA1();

        return 1.0/8.0*pow(A1,2)*convMap[cv::Fi]*convMap[cv::Fj];
    }

    // alpha_s^2 Log^3 DeltaSigma function
    double DeltaSigma::C23(int nf, ConvMap convMap) const {
        double A1 = process -> GetA1();
        double B1 = process -> GetB1(nf);

        return (0.5*A1*B1-1.0/3.0*beta0(nf)*A1)*convMap[cv::Fi]*convMap[cv::Fj]
             + 0.25*A1*(convMap[cv::P1Fi]*convMap[cv::Fj]+convMap[cv::P1Fj]*convMap[cv::Fi]);
    }

    // alpha_s^2 Log^2 DeltaSigma function
    double DeltaSigma::C22(int nf, ConvMap convMap) const {
        double A1 = process -> GetA1();
        double A2 = process -> GetA2(nf);
        double B1 = process -> GetB1(nf);
    
        return 0.5*(pow(B1,2)-beta0(nf)*B1-A2)*convMap[cv::Fi]*convMap[cv::Fj]
             - 0.5*A1*(convMap[cv::C1Fi]*convMap[cv::Fj]+convMap[cv::C1Fj]*convMap[cv::Fi])
             + 0.25*(2*B1-beta0(nf))*(convMap[cv::P1Fi]*convMap[cv::Fj]+convMap[cv::P1Fj]*convMap[cv::Fi])
             + 0.25*(0.5*convMap[cv::P1P1Fi]*convMap[cv::Fj]+0.5*convMap[cv::P1P1Fj]*convMap[cv::Fi]+convMap[cv::P1Fi]*convMap[cv::P1Fj]);
    }

    // alpha_s^2 Log DeltaSigma function
    double DeltaSigma::C21(int nf, ConvMap convMap) const {
        double A1 = process -> GetA1();
        double A2 = process -> GetA2(nf);
        double B1 = process -> GetB1(nf);
        double B2 = process -> GetB2(nf);

        return (-2*ZETA3*pow(A1,2)-B2)*convMap[cv::Fi]*convMap[cv::Fj]
             + (beta0(nf)-B2)*(convMap[cv::C1Fi]*convMap[cv::Fj]+convMap[cv::C1Fj]*convMap[cv::Fi])
             - 0.5*(convMap[cv::C1Fi]*convMap[cv::P1Fj]+convMap[cv::C1Fj]*convMap[cv::P1Fi]
                     +convMap[cv::C1P1Fi]*convMap[cv::Fj]+convMap[cv::C1P1Fj]*convMap[cv::Fi])
             - 0.25*(convMap[cv::P2Fi]*convMap[cv::Fj]+convMap[cv::P2Fj]*convMap[cv::Fi]);
    }

    // alpha_s^2 Log^0 DeltaSigma function
    double DeltaSigma::C20(int nf, ConvMap convMap) const {
        double A1 = process -> GetA1();
        double B1 = process -> GetB1(nf);

        return ZETA3*A1*(-2*B1+4.0/3.0*beta0(nf))*convMap[cv::Fi]*convMap[cv::Fj]
             - ZETA3*A1*(convMap[cv::P1Fi]*convMap[cv::Fj]+convMap[cv::P1Fj]*convMap[cv::Fi])
             + convMap[cv::C1Fi]*convMap[cv::C1Fj]+convMap[cv::C2Fi]*convMap[cv::Fj]+convMap[cv::C2Fj]*convMap[cv::Fi];
    }

}

