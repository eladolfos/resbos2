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

    std::vector<double> CalcTerms(double x1, double x2, double Q) {

    }

    // alpha_s Log Asymptotic function
    double Asymptotic::C11(int nf, ConvMap convMap) {
          
    }

    // alpha_s Log^0 Asymptotic function
    double Asymptotic::C10(int nf, ConvMap convMap) {

    }

    // alpha_s^2 Log^3 Asymptotic function
    double Asymptotic::C23(int nf, ConvMap convMap) {

    }

    // alpha_s^2 Log^2 Asymptotic function
    double Asymptotic::C22(int nf, ConvMap convMap) {

    }

    // alpha_s^2 Log Asymptotic function
    double Asymptotic::C21(int nf, ConvMap convMap) {

    }

    // alpha_s^2 Log^0 Asymptotic function
    double Asymptotic::C20(int nf, ConvMap convMap) {

    }

    // alpha_s^3 Log^5 Asymptotic function
    double Asymptotic::C35(int nf, ConvMap convMap) {

    }

    // alpha_s^3 Log^4 Asymptotic function
    double Asymptotic::C34(int nf, ConvMap convMap) {

    }


    // alpha_s^3 Log^3 Asymptotic function
    double Asymptotic::C33(int nf, ConvMap convMap) {

    }

    // alpha_s^3 Log^2 Asymptotic function
    double Asymptotic::C32(int nf, ConvMap convMap) {

    }

    // alpha_s^3 Log Asymptotic function
    double Asymptotic::C31(int nf, ConvMap convMap) {

    }

    // alpha_s^3 Log^0 Asymptotic function
    double Asymptotic::C30(int nf, ConvMap convMap) {

    }
}
