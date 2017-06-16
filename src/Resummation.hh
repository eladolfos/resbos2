#ifndef RESUMMATION_HH
#define RESUMMATION_HH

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

    class Resummation {
        public: 
            Resummation(Process::Process*, IO::Settings*);
            virtual std::vector<double> GetResummation(double,double,double);
        private:
            Process::Process *process;
            Partons partons;
            int AOrder, BOrder, COrder;
            double C1, C2, C3;
            double bMax;
            NonPertEnum iNonPert;
            std::vector<double> g;

            void SetCFlag(int);
            double FTransform(double,double,double,double,double,int);
            double Sudakov(double,double);
            double SudInt(double,double);
            double CxFCxF(double,double,double,int);
            double NonPert(double,double,double,double);
            double GetA(int,double);
            double GetB(int,double);
    };
}

#endif
