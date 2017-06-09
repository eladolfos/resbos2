#ifndef ASYMPTOTIC_HH
#define ASYMPTOTIC_HH

#include <vector>


namespace Process {
    class Process;
}

namespace Calc {
    typedef std::vector<std::pair<int,int>> Partons;
    class Asymptotic {
        public:
            Asymptotic(Process::Process *p);
            virtual std::vector<double> GetAsymptotic(double,double,double);
        private:
            Process::Process *process;
            Partons partons;
            int order;
            double norm;

            virtual std::vector<double> CalcTerms(double,double,double);

            // alpha_s Asymptotic functions
            double A11(double x1, double x2, double Q);
            double A10(double x1, double x2, double Q);

            // alpha_s^2 Asymptotic functions
            double A23(double x1, double x2, double Q);
            double A22(double x1, double x2, double Q);
            double A21(double x1, double x2, double Q);
            double A20(double x1, double x2, double Q);

            // alpha_s^3 Asymptotic functions
            double A35(double x1, double x2, double Q);
            double A34(double x1, double x2, double Q);
            double A33(double x1, double x2, double Q);
            double A32(double x1, double x2, double Q);
            double A31(double x1, double x2, double Q);
            double A30(double x1, double x2, double Q);
    };
}

#endif
