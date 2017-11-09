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
        double GetSW2() const {return sw2;}
        double GetZCoupl() const {return zcoupl;}
        double GetACoupl() const {return acoupl;}
    private:
        void CalculateParams();

        double sw2, zcoupl, acoupl;
        EWMassScheme massScheme;
        EWInputs inputs;
        double GF, mW, mZ, alpha0, alphaMz, sw, cw, mH, mT;
        double gamW, gamZ, gamH, gamT;
        std::complex<double> mWC, mZC, mHC, mTC, swC, cwC;
        bool fixedAlpha;
};

#endif
