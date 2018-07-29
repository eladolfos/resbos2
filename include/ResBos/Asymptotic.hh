#ifndef ASYMPTOTIC_HH
#define ASYMPTOTIC_HH

#include <vector>
#include <map>

#include "ResBos/Calculation.hh"
#include "ResBos/Enums.hh"

namespace IO {
    class Settings;
}

namespace Beam {
enum class BDF;
}

namespace ResBos {
    typedef std::map<Beam::BDF,double> ConvMap;

    class Process;

    class Asymptotic : virtual public Calculation {
        public:
            // Initialize Asymptotic class
            Asymptotic(const IO::Settings &, ResBos*);
            static Calculation* Create(const IO::Settings &s, ResBos *r) {return new Asymptotic(s,r);}
            std::vector<Conv> GetNeededConvs() const;

            // Calculate Asymptotic piece
            virtual std::vector<double> GetCalc(double,double,double);
            virtual std::vector<double> GetAsymptoticAlphas3(double,double,double);
//            virtual Grid3D GridGen();

        private:
            virtual std::vector<double> CalcTerms(double,double,double,double) const; 
            std::vector<double> CalcTermsAlphas3(double,double,double,double) const;

            // alpha_s Asymptotic functions
            double C11(int,ConvMap,ConvMap) const;
            double C10(int,ConvMap,ConvMap) const;
            
            // alpha_s^2 Asymptotic functions
            double C23(int,ConvMap,ConvMap) const;
            double C22(int,ConvMap,ConvMap) const;
            double C21(int,ConvMap,ConvMap) const;
            double C20(int,ConvMap,ConvMap) const;

            // alpha_s^3 Asymptotic functions
            double C35(int,ConvMap,ConvMap) const;
            double C34(int,ConvMap,ConvMap) const;
            double C33(int,ConvMap,ConvMap) const;
            double C32(int,ConvMap,ConvMap) const;
            double C31(int,ConvMap,ConvMap) const;
            double C30(int,double,ConvMap,ConvMap) const;

            // Scale Dependent functions
            //   alpha_s^2 terms
            double C21log(int,ConvMap,ConvMap,double,double) const;
            double C20log(int,ConvMap,ConvMap,double,double) const;

            //   alpha_s^3 terms
            double C33log(int,ConvMap,ConvMap,double,double) const;
            double C32log(int,ConvMap,ConvMap,double,double) const;
            double C31log(int,ConvMap,ConvMap,double,double) const;
            double C30log(int,ConvMap,ConvMap,double,double) const;

            // Factory variables
            static Registrar registrar;
    };
}

#endif
