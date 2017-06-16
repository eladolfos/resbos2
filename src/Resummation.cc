#include "Resummation.hh"
#include "Process.hh"
#include "Settings.hh"
#include "Pdf.hh"
#include "Utility.hh"

namespace Calc {
    using namespace std::placeholders;

    const int nBesselJ = 60;

    std::vector<double> besselZero = { };

    // Initialize the Resummation class
    Resummation::Resummation(Process::Process *p, IO::Settings *s) {
        process = p;
        partons = process -> GetIncoming();
        AOrder = s->GetSetting<int>("AOrder");
        BOrder = s->GetSetting<int>("BOrder");
        COrder = s->GetSetting<int>("COrder");
        SetCFlag(s->GetSetting<int>("iCFlag"));
    }

    // Driver function to get Resummation piece
    std::vector<double> Resummation::GetResummation(double Q, double qt, double y) {
        std::vector<double> resum;
        if(fabs(y)<process -> GetYMax(Q,qt)) return resum;
        double x1 = Q/process->ECM()*exp(y);
        double x2 = Q/process->ECM()*exp(-y);

        if(x1 > 1 || x2 > 1) return resum;

        for(int resumMode = 0; resumMode < 2; resumMode++) {
            for(int i = 0; i < nBesselJ; i++) {
                double dnlim = besselZero[i];
                double uplim = besselZero[i+1];
                auto FTransformFunc = std::function<double(double)>(std::bind(&Resummation::FTransform,this,_1,Q,qt,x1,x2,resumMode));
                Utility::Integrate FTransformInt(FTransformFunc);
                resum[resumMode] = FTransformInt.Adzint(dnlim,uplim,1E-16,1E-8,2,2);
            }
        }
    }

    double Resummation::FTransform(double eta, double Q, double qt, double x1, double x2, int mode) {
        double b = eta/qt;
        double nonPert = NonPert(b,Q,x1,x2);
        if(nonPert < 1E-16) return 0;

        double sud = Sudakov(b,Q);
        double cfcf = CxFCxF(b,x1,x2,mode);

        return eta*sud*cfcf*nonPert*Utility::BesJ0(eta);
    }

    double Resummation::NonPert(double b, double Q, double x1, double x2) {
        switch(iNonPert) {
            case NonPertEnum::Gaussian:
                return 0;
            case NonPertEnum::BLNY:
                return 0;
            case NonPertEnum::SIYY:
                return 0;
        }
    }

    double Resummation::Sudakov(double b, double Q) {
        double bStar = b/sqrt(1+pow(b/bMax,2));

        double uplim = 2*log(C2*Q);
        double dnlim = 2*log(C1/bStar);

        auto SudFunc = std::function<double(double)>(std::bind(&Resummation::SudInt,this,_1,Q));
        Utility::Integrate SudIntegral(SudFunc);
        if(uplim > dnlim) return exp(-SudIntegral.Adzint(dnlim,uplim,1E-16,1E-8,2,2));
        else return exp(SudIntegral.Adzint(dnlim,uplim,1E-16,1E-8,2,2));
    }

    double Resummation::SudInt(double logMu2, double Q) {
        double mu = sqrt(exp(logMu2));
        double alpi = process -> pdf -> Alpi(mu);
        int nf = process -> pdf -> NF(mu);

        double sQ = C2*Q;
        double dlQ = log(sQ*sQ)-logMu2;
        return GetA(nf,alpi)*dlQ+GetB(nf,alpi);
    }

    double Resummation::CxFCxF(double b, double x1, double x2, int mode) {
         
    }
}





