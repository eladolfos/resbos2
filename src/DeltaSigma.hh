#ifndef DELTASIGMA_HH
#define DELTASIGMA_HH

#include <vector>
#include <map>
#include "Enums.hh"


namespace Process {
    class Process;
}

namespace IO {
    class Settings;
}

namespace Calc {
    typedef std::vector<std::pair<int,int>> Partons;
    typedef std::map<ConvValues,double> ConvMap;

    class DeltaSigma {
        public:
            DeltaSigma(Process::Process*, IO::Settings*);
            virtual std::vector<double> GetDeltaSigma(double,double,double);
            void Test();
        private:
            Process::Process *process;
            Partons partons;
            int order;
            double muF, muR;

            virtual std::vector<double> CalcTerms(double,double,double,double) const;

            // alpha_s DeltaSigma functions
            double C12(int,ConvMap) const;
            double C11(int,ConvMap) const;
            double C10(int,ConvMap) const;

            // alpha_s^2 DeltaSigma functions
            double C24(int,ConvMap) const;
            double C23(int,ConvMap) const;
            double C22(int,ConvMap) const;
            double C21(int,ConvMap) const;
            double C20(int,ConvMap) const;

            // Scale Dependent functions
            //   alpha_s terms
            double C10log(int,ConvMap,double,double) const;

            //   alpha_s^2 terms
            double C22log(int,ConvMap,double,double) const;
            double C21log(int,ConvMap,double,double) const;
            double C20log(int,ConvMap,double,double) const;

    };
}

#endif

