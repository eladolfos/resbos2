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
    }

    // Driver function to get Asymptotic piece
    std::vector<double> Asymptotic::GetAsymptotic(double Q, double qt, double y) {
        double x1 = Q/process->ECM()*exp(y); 
        double x2 = Q/process->ECM()*exp(-y); 

        std::vector<double> asym = CalcTerms(Q,qt,y);

    }

    // alpha_s Log Asymptotic function
    double Asymptotic::A11(double x1, double x2, double Q) {

    }

    // alpha_s Log^0 Asymptotic function
    double Asymptotic::A10(double x1, double x2, double Q) {

    }

    // alpha_s^2 Log^3 Asymptotic function
    double Asymptotic::A23(double x1, double x2, double Q) {

    }

    // alpha_s^2 Log^2 Asymptotic function
    double Asymptotic::A22(double x1, double x2, double Q) {

    }

    // alpha_s^2 Log Asymptotic function
    double Asymptotic::A21(double x1, double x2, double Q) {

    }

    // alpha_s^2 Log^0 Asymptotic function
    double Asymptotic::A20(double x1, double x2, double Q) {

    }

    // alpha_s^3 Log^5 Asymptotic function
    double Asymptotic::A35(double x1, double x2, double Q) {

    }

    // alpha_s^3 Log^4 Asymptotic function
    double Asymptotic::A34(double x1, double x2, double Q) {

    }


    // alpha_s^3 Log^3 Asymptotic function
    double Asymptotic::A33(double x1, double x2, double Q) {

    }

    // alpha_s^3 Log^2 Asymptotic function
    double Asymptotic::A32(double x1, double x2, double Q) {

    }

    // alpha_s^3 Log Asymptotic function
    double Asymptotic::A31(double x1, double x2, double Q) {

    }

    // alpha_s^3 Log^0 Asymptotic function
    double Asymptotic::A30(double x1, double x2, double Q) {

    }
}
