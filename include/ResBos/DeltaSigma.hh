#ifndef DELTASIGMA_HH
#define DELTASIGMA_HH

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

typedef std::map<Beam::BDF,double> ConvMap;
namespace ResBos {
    class ResBos;

    class DeltaSigma : public Calculation {
        public:
            // Initialize Asymptotic class
            DeltaSigma(const IO::Settings&, ResBos*);
            static Calculation* Create(const IO::Settings &s, ResBos* r) {return new DeltaSigma(s,r);}
            std::vector<Conv> GetNeededConvs() const;

            // Calculate Asymptotic piece
            virtual std::vector<double> GetCalc(double,double,double);
//            virtual Grid3D GridGen();

        private:
            virtual std::vector<double> CalcTerms(double,double,double,double) const; 

            // alpha_s DeltaSigma functions
            double V12(int,ConvMap,ConvMap) const;
            double V11(int,ConvMap,ConvMap) const;
            double V10(int,ConvMap,ConvMap) const;
            
            // alpha_s^2 DeltaSigma functions
            double V24(int,ConvMap,ConvMap) const;
            double V23(int,ConvMap,ConvMap) const;
            double V22(int,ConvMap,ConvMap) const;
            double V21(int,ConvMap,ConvMap) const;
            double V20(int,ConvMap,ConvMap) const;

            // alpha_s^3 DeltaSigma functions
            double V36(int,ConvMap,ConvMap) const;
            double V35(int,ConvMap,ConvMap) const;
            double V34(int,ConvMap,ConvMap) const;
            double V33(int,ConvMap,ConvMap) const;
            double V32(int,ConvMap,ConvMap) const;
            double V31(int,double,ConvMap,ConvMap) const;
            double V30(int,double,ConvMap,ConvMap) const;

            // Scale Dependent functions
            //   alpha_s terms
            double V10log(int,ConvMap,ConvMap,double,double) const;

            //   alpha_s^2 terms
            double V22log(int,ConvMap,ConvMap,double,double) const;
            double V21log(int,ConvMap,ConvMap,double,double) const;
            double V20log(int,ConvMap,ConvMap,double,double) const;

            // Factory variables
            static Registrar registrar;
    };
}

#endif
