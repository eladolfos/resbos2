#ifndef ASYMPTOTIC_HH
#define ASYMPTOTIC_HH

#include <vector>
#include <map>
#include "Enums.hh"


namespace Process {
    class Process;
}

namespace Calc {
    typedef std::vector<std::pair<int,int>> Partons;
    typedef std::map<ConvValues,double> ConvMap;

    class Asymptotic {
        public:
            Asymptotic(Process::Process *p);
            virtual std::vector<double> GetAsymptotic(double,double,double);
        private:
            Process::Process *process;
            Partons partons;
            int order;
            double scale;

            virtual std::vector<double> CalcTerms(double,double,double);

            // alpha_s Asymptotic functions
            double C11(int,ConvMap);
            double C10(int,ConvMap);

            // alpha_s^2 Asymptotic functions
            double C23(int,ConvMap);
            double C22(int,ConvMap);
            double C21(int,ConvMap);
            double C20(int,ConvMap);

            // alpha_s^3 Asymptotic functions
            double C35(int,ConvMap);
            double C34(int,ConvMap);
            double C33(int,ConvMap);
            double C32(int,ConvMap);
            double C31(int,ConvMap);
            double C30(int,ConvMap);
    };
}

#endif
