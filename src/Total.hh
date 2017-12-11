#ifndef TOTAL_HH
#define TOTAL_HH 

#include <vector>
#include <cmath>

#include "Enums.hh"

namespace IO {
    class Settings;
}

namespace Process {
    class Process;
}

namespace ResBos {
    typedef std::vector<std::pair<int,int>> Partons;
    class Resummation;
    class Asymptotic;

    class Total : public ResBos {
        public:
            Total(const IO::Settings &s, Process::Process *p);
            static ResBos* Create(const IO::Settings &s, Process::Process *p) {return new Total(s,p);}
            virtual std::vector<double> GetCalc(double,double,double);
            std::vector<Conv> GetNeededConvs() const;
        private:
            // Private variables
            NonPertEnum iNonPert;
            std::vector<double> g;
            double bMax, Q0;

            // Static private variables
            static constexpr double p00=1.0,p02=-1.0/9.0/2.0/(8.0*8.0),p04=9.0*25.0*49.0/24.0/pow(8.0,4);
            static constexpr double q01=-1.0/8.0,q03=9.0*25.0/6.0/pow(8.0,3);
            static constexpr double sudErr=1E-4;
            
            // Factory variables
            static Registrar registrar;
    };
}

#endif
