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
            static std::unique_ptr<Calculation> Create() {
                return std::unique_ptr<Total>(new Total());
            }
            void Initialize(IO::Settings*,ResBos*);

            static std::string GetName() {return "Total";}
            bool IsRegistered() {return registered;}

            void CalcCrossing();
            virtual std::vector<double> GetCalcCrossing(double,double,double);
            virtual std::vector<double> GetCalc(double,double,double);
            std::vector<Conv> GetNeededConvs() const;

        protected:
            Total() {};
            static bool registered;

        private:
            virtual std::vector<double> GetResummation(double,double,double);
            virtual std::vector<double> GetAsymptotic(double,double,double);
    };
}

#endif
