#ifndef ELECTROWEAK_HH
#define ELECTROWEAK_HH

#include <complex>

#include "Enums.hh"

namespace IO {
    class Settings;
}

class Electroweak {
    public:
        Electroweak(IO::Settings &s);
        std::complex<double> GetSW2() const {return sw2;}
        std::complex<double> GetZCoupl() const {return zcoupl;}
        std::complex<double> GetACoupl() const {return acoupl;}
        std::complex<double> GetWCoupl() const {return wcoupl;}
        std::complex<double> GetMzComplex() const {return mZ;}
        double GetMzReal() const {return real(mZ);}
        double GetGamZ() const {return gamZ;}
        std::complex<double> GetMwComplex() const {return mW;}
        double GetMwReal() const {return real(mW);}
        double GetGamW() const {return gamW;}
        std::complex<double> GetMhComplex() const {return mH;}
        double GetMhReal() const {return real(mH);}
        double GetGamH() const {return gamH;}
        std::complex<double> GetMtComplex() const {return mT;}
        double GetMtReal() const {return real(mT);}
        double GetGamT() const {return gamT;}
    private:
        void CalculateParams();

        std::complex<double> sw2, mW, mZ, alpha0, alphaMz, sw, cw, mH, mT;
        std::complex<double> acoupl, zcoupl, wcoupl;
        EWMassScheme massScheme;
        EWInputs inputs;
        double GF, gamW, gamZ, gamH, gamT;
        bool fixedAlpha;
};

#endif
