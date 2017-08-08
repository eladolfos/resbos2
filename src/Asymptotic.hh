#ifndef ASYMPTOTIC_HH
#define ASYMPTOTIC_HH

#include <vector>
#include <map>
#include "Enums.hh"
#include <functional>

namespace Process {
    class Process;
}

namespace IO {
    class Settings;
}

namespace Calc {
    typedef std::vector<std::pair<int,int>> Partons;
    typedef std::map<ConvValues,double> ConvMap;

    class Asymptotic {
        public:
            Asymptotic(Process::Process*, IO::Settings*);
            virtual std::vector<double> GetAsymptotic(double,double,double);
            virtual std::vector<double> GetAsymptoticAlphas3(double,double,double);
            std::function<double(double*,double)> GetXSect();
            double XSect(double*,double);
            void Test();
        private:
            Process::Process *process;
            Partons partons;
            int order;
            double muF, muR;

            virtual std::vector<double> CalcTerms(double,double,double,double) const;
            virtual std::vector<double> CalcTermsAlphas3(double,double,double,double) const;

            // alpha_s Asymptotic functions
            double C11(int,ConvMap) const;
            double C10(int,ConvMap) const;

            // alpha_s^2 Asymptotic functions
            double C23(int,ConvMap) const;
            double C22(int,ConvMap) const;
            double C21(int,ConvMap) const;
            double C20(int,ConvMap) const;

            // alpha_s^3 Asymptotic functions
            double C35(int,ConvMap) const;
            double C34(int,ConvMap) const;
            double C33(int,ConvMap) const;
            double C32(int,ConvMap) const;
            double C31(int,ConvMap) const;
            double C30(int,double,ConvMap) const;

            // Scale Dependent functions
            //   alpha_s^2 terms
            double C21log(int,ConvMap,double,double) const;
            double C20log(int,ConvMap,double,double) const;

            //   alpha_s^3 terms
            double C33log(int,ConvMap,double,double) const;
            double C32log(int,ConvMap,double,double) const;
            double C31log(int,ConvMap,double,double) const;
            double C30log(int,ConvMap,double,double) const;
    };
}

#endif
