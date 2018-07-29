#ifndef TOTAL_HH
#define TOTAL_HH 

#include <vector>
#include <cmath>

#include "ResBos/Resummation.hh"
#include "ResBos/Asymptotic.hh"
#include "ResBos/Enums.hh"

namespace IO {
    class Settings;
}

namespace ResBos {
    typedef std::vector<std::pair<int,int>> Partons;
    class ResBos;

    class Total : public Resummation, public Asymptotic {
        public:
            Total(const IO::Settings&, ResBos*);
            static Calculation* Create(const IO::Settings &s, ResBos *r) {return new Total(s,r);}
            void CalcCrossing();
            virtual std::vector<double> GetCalcCrossing(double,double,double);
            virtual std::vector<double> GetCalc(double,double,double);
            std::vector<Conv> GetNeededConvs() const;
        private:
            virtual std::vector<double> GetResummation(double,double,double);
            virtual std::vector<double> GetAsymptotic(double,double,double);

            // Factory variables
            static Registrar registrar;
    };
}

#endif
