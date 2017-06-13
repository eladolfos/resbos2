#include "Asymptotic.hh"
#include "Process.hh"
#include "Convolution.hh"
#include "Pdf.hh"
#include "HoppetInterface.hh"
#include "QCDConst.hh"

namespace Calc {
    using namespace QCD;

    // Initialize the asymptotic class;
    Asymptotic::Asymptotic(Process::Process *p) {
        process = p;
        partons = process -> GetIncoming();
        order = process -> GetAsymptoticOrder();
        scale = process -> GetAsymptoticScale();
    }

    // Driver function to get Asymptotic piece
    std::vector<double> Asymptotic::GetAsymptotic(double Q, double qt, double y) {
        double x1 = Q/process->ECM()*exp(y); 
        double x2 = Q/process->ECM()*exp(-y); 

        std::vector<double> asym;

        if(x1 > 1 || x2 > 1) {
            return asym;
        }

        double logQ = 2*log(scale*Q/qt);
        asym = CalcTerms(x1,x2,logQ);
        double coupl = process -> GetCoupling(Q);
        for(int i = 0; i < asym.size(); i++) asym[i] *= hbarc2*process->pdf->Alpi(scale*Q)/qt/pow(process->ECM(),2)*coupl;
        return asym;
    }

    std::vector<double> Asymptotic::CalcTerms(double x1, double x2, double Q) const {

    }
            
    typedef ConvValues cv;
    ConvMap Asymptotic::CalcMap(int pid1, int pid2, double x1, double x2, double Q) const {
        ConvMap convMap;
        convMap[cv::Fi] = process -> pdf -> Apdf(pid1,x1,Q);
        convMap[cv::Fj] = process -> pdf -> Apdf(pid2,x2,Q);
        convMap[cv::P1Fi] = process -> hoppet -> GetConvolution(pid1,x1,Q,1);
        convMap[cv::P1Fj] = process -> hoppet -> GetConvolution(pid2,x2,Q,1);
        convMap[cv::P2Fi] = process -> hoppet -> GetConvolution(pid1,x1,Q,2);
        convMap[cv::P2Fj] = process -> hoppet -> GetConvolution(pid2,x2,Q,2);
        convMap[cv::P3Fi] = process -> hoppet -> GetConvolution(pid1,x1,Q,3);
        convMap[cv::P3Fj] = process -> hoppet -> GetConvolution(pid2,x2,Q,3);
        convMap[cv::P1P1Fi] = process -> hoppet -> GetConvolution(pid1,x1,Q,1,1);
        convMap[cv::P1P1Fj] = process -> hoppet -> GetConvolution(pid2,x2,Q,1,1);
        convMap[cv::P1P1P1Fi] = process -> hoppet -> GetConvolution(pid1,x1,Q,1,1,1);
        convMap[cv::P1P1P1Fj] = process -> hoppet -> GetConvolution(pid2,x2,Q,1,1,1);
        convMap[cv::C1Fi] = process -> GetC1f(pid1,x1,Q);
        convMap[cv::C1Fj] = process -> GetC1f(pid2,x2,Q);
        convMap[cv::C1P1Fi] = process -> GetC1P1f(pid1,x1,Q);
        convMap[cv::C1P1Fj] = process -> GetC1P1f(pid2,x2,Q);
        convMap[cv::C1P2Fi] = process -> GetC1P2f(pid1,x1,Q);
        convMap[cv::C1P2Fj] = process -> GetC1P2f(pid2,x2,Q);
        convMap[cv::C1P1P1Fi] = process -> GetC1P1P1f(pid1,x1,Q);
        convMap[cv::C1P1P1Fj] = process -> GetC1P1P1f(pid2,x2,Q);
        convMap[cv::C2Fi] = process -> GetC2f(pid1,x1,Q);
        convMap[cv::C2Fj] = process -> GetC2f(pid2,x2,Q);
        convMap[cv::C2P1Fi] = process -> GetC2P1f(pid1,x1,Q);
        convMap[cv::C2P1Fj] = process -> GetC2P1f(pid2,x2,Q);
    }

    // alpha_s Log Asymptotic function
    double Asymptotic::C11(int nf, ConvMap convMap) const {
        return 2*process->GetA1()*convMap[cv::Fi]*convMap[cv::Fj];
    }

    // alpha_s Log^0 Asymptotic function
    double Asymptotic::C10(int nf, ConvMap convMap) const {
        return 2*process->GetB1(nf)*convMap[cv::Fi]*convMap[cv::Fj]
             + convMap[cv::P1Fi]*convMap[cv::P1Fj];
    }

    // alpha_s^2 Log^3 Asymptotic function
    double Asymptotic::C23(int nf, ConvMap convMap) const {
        return -pow(process->GetA1(),2)*convMap[cv::Fi]*convMap[cv::Fj];
    }

    // alpha_s^2 Log^2 Asymptotic function
    double Asymptotic::C22(int nf, ConvMap convMap) const {
        double A1 = process -> GetA1();

        return A1*(-3*process->GetB1(nf)+2*beta0(nf))*convMap[cv::Fi]*convMap[cv::Fj]
             - 1.5*A1*(convMap[cv::P1Fi]*convMap[cv::Fj]+convMap[cv::P1Fj]*convMap[cv::Fi]);
    }

    // alpha_s^2 Log Asymptotic function
    double Asymptotic::C21(int nf, ConvMap convMap) const {
        double A1 = process -> GetA1();
        double B1 = process -> GetB1(nf);
        double A2 = process -> GetA2(nf);

        return 2*A1*(convMap[cv::Fi]*convMap[cv::C1Fj]+convMap[cv::Fj]*convMap[cv::C1Fi])
             + 2*(-pow(B1,2)+beta0(nf)+A2)*convMap[cv::Fi]*convMap[cv::Fj]
             + (beta0(nf)-2*B1)*(convMap[cv::Fi]*convMap[cv::P1Fj]+convMap[cv::Fj]*convMap[cv::P1Fi])
             - convMap[cv::P1Fi]*convMap[cv::P1Fj]-0.5*(convMap[cv::P1Fi]*convMap[cv::Fj]+convMap[cv::P1Fj]*convMap[cv::Fi]);
    }

    // alpha_s^2 Log^0 Asymptotic function
    double Asymptotic::C20(int nf, ConvMap convMap) const {
        double A1 = process -> GetA1();
        double B1 = process -> GetB1(nf);
        double A2 = process -> GetA2(nf);
        double B2 = process -> GetB2(nf);

        return (4*ZETA3*pow(A1,2)+2*B2)*convMap[cv::Fi]*convMap[cv::Fj]
             + 2*(B1-beta0(nf))*(convMap[cv::C1Fi]*convMap[cv::Fj]+convMap[cv::C1Fj]*convMap[cv::Fi])
             + convMap[cv::C1Fi]*convMap[cv::P1Fj]+convMap[cv::C1Fj]*convMap[cv::P1Fi]
             + convMap[cv::C1P1Fi]*convMap[cv::Fj]+convMap[cv::C1P1Fj]*convMap[cv::Fi]
             + 0.5*(convMap[cv::P2Fi]*convMap[cv::Fj]+convMap[cv::P2Fj]*convMap[cv::Fi]);
    }

    // alpha_s^3 Log^5 Asymptotic function
    double Asymptotic::C35(int nf, ConvMap convMap) const {
        return 0.25*pow(process->GetA1(),3)*convMap[cv::Fi]*convMap[cv::Fj];
    }

    // alpha_s^3 Log^4 Asymptotic function
    double Asymptotic::C34(int nf, ConvMap convMap) const {
        double A1 = process -> GetA1();
        double B1 = process -> GetB1(nf);

        return (5.0/4.0*B1-5.0/3.0*beta0(nf))*pow(A1,2)*convMap[cv::Fi]*convMap[cv::Fj]
             + 5.0/8.0*pow(A1,2)*(convMap[cv::P1Fi]*convMap[cv::Fj]+convMap[cv::P1Fj]*convMap[cv::Fi]);
    }


    // alpha_s^3 Log^3 Asymptotic function
    double Asymptotic::C33(int nf, ConvMap convMap) const {
        double A1 = process -> GetA1();
        double A2 = process -> GetA2(nf);
        double B1 = process -> GetB1(nf);

        return (-2*A2*A1+2*A1*pow(B1,2)-14.0/3.0*beta0(nf)*A1*B1+2*pow(beta0(nf),2)*A1)*convMap[cv::Fi]*convMap[cv::Fj]
             - pow(A1,2)*(convMap[cv::C1Fi]*convMap[cv::Fj]+convMap[cv::C1Fj]*convMap[cv::Fi])
             + (2*A1*B1-7.0*beta0(nf)*A1/3.0)*(convMap[cv::P1Fi]*convMap[cv::Fj]+convMap[cv::P1Fj]*convMap[cv::Fi])
             + A1*(convMap[cv::P1Fi]*convMap[cv::P1Fj]+0.5*convMap[cv::P1P1Fi]*convMap[cv::Fj]+0.5*convMap[cv::P1P1Fj]*convMap[cv::Fi]);
    }

    // alpha_s^3 Log^2 Asymptotic function
    double Asymptotic::C32(int nf, ConvMap convMap) const {
        double A1 = process -> GetA1(); 
        double A2 = process -> GetA2(nf); 
        double B1 = process -> GetB1(nf); 
        double B2 = process -> GetB2(nf); 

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
        double A1 = process -> GetA1();
        double A2 = process -> GetA2(nf); 
        double A3 = process -> GetA3(nf); 
        double B1 = process -> GetB1(nf); 
        double B2 = process -> GetB2(nf); 
       
        return (-4*B1*B2-20*ZETA3*pow(A1,2)*B1+80*beta0(nf)/3*ZETA3*pow(A1,2)+2*beta1(nf)*B1+4*beta0(nf)*B2+2*A3)*convMap[cv::Fi]*convMap[cv::Fj]
             - (10*ZETA3*pow(A1,2)+2*B2-beta1(nf))*(convMap[cv::P1Fi]*convMap[cv::Fj]+convMap[cv::P1Fj]*convMap[cv::Fi])
             - 0.25*(convMap[cv::P2P1Fi]*convMap[cv::Fj]+convMap[cv::P2P1Fj]*convMap[cv::Fi]+convMap[cv::P1P2Fi]*convMap[cv::Fj]+convMap[cv::P1P2Fj]*convMap[cv::Fi]
                     +2*(convMap[cv::P2Fi]*convMap[cv::P1Fj]+convMap[cv::P2Fj]*convMap[cv::P1Fi]))
             + (beta0(nf)-B1)*(convMap[cv::P2Fi]*convMap[cv::Fj]+convMap[cv::P2Fj]*convMap[cv::Fi])
             + (6*beta0(nf)*B1-2*pow(B1,2)+2*A2-4*pow(beta0(nf),2))*(convMap[cv::C1Fi]*convMap[cv::Fj]+convMap[cv::C1Fj]*convMap[cv::Fi])
             + (3*beta0(nf)-2*B1)*(convMap[cv::C1P1Fi]*convMap[cv::Fj]+convMap[cv::C1P1Fj]*convMap[cv::Fj]
                     +convMap[cv::C1Fi]*convMap[cv::P1Fj]+convMap[cv::C1Fj]*convMap[cv::P1Fi])
             + 2*A1*(convMap[cv::C2Fi]*convMap[cv::Fj]+convMap[cv::C2Fj]*convMap[cv::Fi]+convMap[cv::C1Fi]*convMap[cv::C1Fj])
             - (convMap[cv::C1P1Fi]*convMap[cv::P1Fj]+convMap[cv::C1P1Fj]*convMap[cv::P1Fi])
             - 0.5*(convMap[cv::C1Fi]*convMap[cv::P1P1Fj]+convMap[cv::C1Fj]*convMap[cv::P1P1Fi]
                     +convMap[cv::C1P1P1Fi]*convMap[cv::Fj]+convMap[cv::C1P1P1Fj]*convMap[cv::Fi]);
    }

    // alpha_s^3 Log^0 Asymptotic function
    double Asymptotic::C30(int nf, ConvMap convMap) const {
        double A1 = process -> GetA1();
        double A2 = process -> GetA2(nf); 
        double A3 = process -> GetA3(nf); 
        double B1 = process -> GetB1(nf); 
        double B2 = process -> GetB2(nf); 
        double B3 = process -> GetB3(nf); 

        return (8*ZETA3*A1*A2-12*ZETA5*pow(A1,3)-8*ZETA3*A1*pow(B1,2)+56*beta0(nf)/3*ZETA3*A1*B1-8*ZETA3*pow(beta0(nf),2)*A1+2*B3)*convMap[cv::Fi]*convMap[cv::Fj]
             + (28*beta0(nf)/3*ZETA3*A1-8*ZETA3*A1*B1)*(convMap[cv::P1Fi]*convMap[cv::Fj]+convMap[cv::P1Fj]*convMap[cv::Fi])
             - 2*(convMap[cv::P1P1Fi]*convMap[cv::Fj]+convMap[cv::P1P1Fj]*convMap[cv::Fi]+2*convMap[cv::P1Fi]*convMap[cv::P1Fj])
             + (4*ZETA3*pow(A1,2)+2*B2-2*beta1(nf))*(convMap[cv::C1Fi]*convMap[cv::Fj]+convMap[cv::C1Fj]*convMap[cv::Fi])
             + 0.5*(convMap[cv::C1Fi]*convMap[cv::P2Fj]+convMap[cv::C1Fj]*convMap[cv::P2Fi]+convMap[cv::C1P2Fi]*convMap[cv::Fj]+convMap[cv::C1P2Fj]*convMap[cv::Fi])
             + (2*B1-4*beta0(nf))*(convMap[cv::C2Fi]*convMap[cv::Fj]+convMap[cv::C2Fj]*convMap[cv::Fi])
             + (convMap[cv::C2P1Fi]*convMap[cv::Fj]+convMap[cv::C2P1Fj]*convMap[cv::Fi]+convMap[cv::C2Fi]*convMap[cv::P1Fj]+convMap[cv::C2Fj]*convMap[cv::P1Fi])
             + (2*B1-4*beta0(nf))*(convMap[cv::C1Fi]*convMap[cv::C1Fj])
             + (convMap[cv::C1P1Fi]*convMap[cv::C1Fj]+convMap[cv::C1P1Fj]*convMap[cv::C1Fi])
             + 0.25*(convMap[cv::P3Fi]*convMap[cv::Fj]+convMap[cv::P3Fj]*convMap[cv::Fi]);
    }
}
