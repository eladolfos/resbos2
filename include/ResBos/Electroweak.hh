#ifndef ELECTROWEAK_HH
#define ELECTROWEAK_HH

#include <complex>
#include <map>

#include "ResBos/Enums.hh"

namespace IO {
    class Settings;
}

class Electroweak {
    public:
        // Constructors and Destructors
        Electroweak(const IO::Settings *s);
        virtual ~Electroweak() {};

        // MCFM Init
        virtual void MCFMInit(double mzIn, double mwIn, double GFin);

        // Getters
        virtual std::complex<double> GetAlpha0() const {return alpha0;}
        virtual std::complex<double> GetSW2() const {return sws;}
        virtual double GetGF() const {return GF;}

        virtual std::complex<double> GetZCoupl() const {return zcoupl;}
        virtual std::complex<double> GetACoupl() const {return acoupl;}
        virtual std::complex<double> GetWCoupl() const {return wcoupl;}

        virtual std::complex<double> GetMzComplex() const {return mZ;}
        virtual double GetMzReal() const {return real(mZ);}
        virtual double GetGamZ() const {return gamZ;}

        virtual std::complex<double> GetMwComplex() const {return mW;}
        virtual double GetMwReal() const {return real(mW);}
        virtual double GetGamW() const {return gamW;}

        virtual std::complex<double> GetMhComplex() const {return mH;}
        virtual double GetMhReal() const {return real(mH);}
        virtual double GetGamH() const {return gamH;}

        virtual std::complex<double> GetMtComplex() const {return mT;}
        virtual double GetMtReal() const {return real(mT);}
        virtual double GetGamT() const {return gamT;}

        virtual double GetCKM(int pid1, int pid2) const {return CKM.at(std::abs(pid1*pid2));}

    private:
        void CalculateParams();

        std::complex<double> sws, mW, mZ, alpha0, alphaMz, sw, cw, mH, mT;
        std::complex<double> acoupl, zcoupl, wcoupl;
        EWMassScheme massScheme;
        EWInputs inputs;
        double GF, gamW, gamZ, gamH, gamT;
        bool fixedAlpha;
        std::map<int,double> CKM;
};

#endif
