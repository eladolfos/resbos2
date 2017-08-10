#ifndef RESUMMATION_HH
#define RESUMMATION_HH

#include <vector>
#include <cmath>
#include <map>
#include <functional>
#include "Enums.hh"
#include "QCDConst.hh"

namespace Process {
    class Process;
}

namespace IO {
    class Settings;
}

namespace Calc {
    typedef std::vector<std::pair<int,int>> Partons;

    class Variation;

    class Resummation {
        public: 
            Resummation(Process::Process*, IO::Settings*);
            virtual std::vector<double> GetResummation(double,double,double);
            virtual std::vector<double> GetResummationVegas(double,double,double,double);
            virtual double GetResummationVegasTest(double,double,double,double);
            void TestBSpace();
            std::function<double(double*,double)> GetXSect();
            double XSect(double*, double);
        private:
            Process::Process *process;
            Partons partons1, partons2; // To allow for processes with interference such as DY
            int AOrder, BOrder, COrder, HOrder;
            double C1, C2, C3;
            double bMax, Q0;
            NonPertEnum iNonPert;
            std::vector<double> g;

            double FTransform(double,double,double,double,double,int);
            double Sudakov(double,double);
            double SudInt(double,double);
            double CxFCxF(double,double,double,int);
            double NonPert(double,double,double,double);
            double GetA(int,double,double C1=QCD::B0);
            double GetB(int,double,double C1=QCD::B0,double C2=1);
            double FTAsym(double,double,double,double,double,int);
            std::vector<double> FICIS(double,double,double,double,double,int);
            double FIC(double,double,double,double,double,int);
            double FIS(double,double,double,double,double,int);
            inline double GetBStar(double b) {return b/sqrt(1+pow(b/bMax,2));}

            // Vector resummation functions
            std::vector<double> FTransformVec(double,double,double,double,double);
            std::vector<double> CxFCxFVec(double,double,double);

            // Resummation for variations
            virtual std::vector<double> GetResummationVegasVar(double,double,double,double,Variation*);
            std::vector<double> FTransformVecVar(double,double,double,double,double,Variation*);
            std::vector<double> CxFCxFVecVar(double,double,double,Variation*);
            double SudakovVar(double,double,Variation*);
            double SudIntVar(double,double,Variation*);

            static constexpr double p00 = 1.0, p02 = -1.0*9.0/2.0/(8.0*8.0), p04=1.0*9.0*25.0*49.0/24.0/pow(8.0,4);
            static constexpr double q01 = -1.0/8.0, q03 = 9.0*25.0/6.0/pow(8.0,3);
            const double sudErr = 1E-4;
    };
}

#endif
