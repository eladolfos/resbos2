#include "Resummation.hh"
#include "Process.hh"
#include "Settings.hh"
#include "Pdf.hh"
#include "Utility.hh"
#include "QCDConst.hh"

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
        Q0 = s->GetSetting<double>("Q0");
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
            double resTot = 0;
            int i;
            for(i = 0; i < nBesselJ; i++) {
                double dnlim = besselZero[i];
                double uplim = besselZero[i+1];
                auto FTransformFunc = std::function<double(double)>(std::bind(&Resummation::FTransform,this,_1,Q,qt,x1,x2,resumMode));
                Utility::Integrate FTransformInt(FTransformFunc);
                double res = FTransformInt.Adzint(dnlim,uplim,1E-16,1E-8,2,2);

                resTot += res;
                if(std::abs(res/resTot) < sudErr && i > 0) break;
            }

            double bE = besselZero[i]/qt;
            double res = FTAsym(bE,x1,x2,Q*Q,qt,resumMode);
            resTot /= (2*qt*qt);
            resTot += res;

            double HardPart = 1.0;
            double muR = C2*Q;

            if(process->GetScheme() == Scheme::CFG) HardPart = process -> H(muR);
            double coupl = process -> SetCoupling(Q);
            resum[resumMode] = resTot*coupl*QCD::hbarc2/pow(process->ECM(),2)*2*qt*HardPart;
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

    // Calculation of Non-Pert functions. To add a new function, make sure to also add it to Enums.hh
    double Resummation::NonPert(double b, double Q, double x1, double x2) {
        double b2 = b*b;
        switch(iNonPert) {
            case NonPertEnum::Gaussian:
                return exp(-b2*g[0]);
            case NonPertEnum::BLNY:
                return exp(-b2*(g[0]+g[2]*log(100*x1*x2)+g[1]*log(Q/2.0/Q0)));
            case NonPertEnum::SIYY:
                double x0 = 0.01, lambda = 0.2;
                return exp(-(b2*(g[0]+g[2]*(pow(x0/x1,lambda)+pow(x0/x2,lambda)))+log(b/GetBStar(b))*log(Q/Q0)));
        }
    }

    double Resummation::Sudakov(double b, double Q) {
        double bStar = GetBStar(b);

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
        double convPart1a, convPart2a, convPart1b, convPart2b;
        double bStar = GetBStar(b);
        double mu = C3/bStar;
        double result1 = 0, result2 = 0;
        int nf = process -> pdf -> NF(mu);
        for(auto parton : partons) {
            convPart1a = process -> GetCf(parton.first,x1,mu);
            convPart2a = process -> GetCf(parton.first,x2,mu);
            convPart1b = process -> GetCf(parton.second,x2,mu);
            convPart2b = process -> GetCf(parton.second,x1,mu);
            
            result1 += convPart1a*convPart1b;
            result2 += convPart2a*convPart2b;
        }

        if(mode == 0) return result1+result2;
        else return result1-result2;
    }

    double Resummation::FTAsym(double b, double x1, double x2, double s, double qt, int mode) {
        double dbe = 1.0/(b*qt*qt);

        double fic0 = FIC(b,x1,x2,s,qt,mode);
        double fic1 = (FIC(b+dbe/2.0,x1,x2,s,qt,mode)-FIC(b-dbe/2.0,x1,x2,s,qt,mode))/dbe;
        double fic2 = (FIC(b+dbe,x1,x2,s,qt,mode)-2.0*FIC(b,x1,x2,s,qt,mode)+FIC(b-dbe,x1,x2,s,qt,mode))/dbe/dbe;

        double fis0 = FIS(b,x1,x2,s,qt,mode);
        double fis1 = (FIS(b+dbe/2.0,x1,x2,s,qt,mode)-FIS(b-dbe/2.0,x1,x2,s,qt,mode))/dbe;
        double fis2 = (FIS(b+dbe,x1,x2,s,qt,mode)-2.0*FIS(b,x1,x2,s,qt,mode)+FIC(b-dbe,x1,x2,s,qt,mode))/dbe/dbe;

        double t1 = b*qt-M_PI/4.0;
        double t2 = cos(t1);
        double t3 = sin(t1);
        double t4 = 1.0/qt;

        double yic = t2*(-t4*t4*fic1)+t3*(-t4*fic0+t4*t4*t4*fic2);
        double yis = t3*(-t4*t4*fis1)+t2*(t4*fic0-t4*t4*t4*fic2);

        return 0.5*(yic-yis);
    }

    std::vector<double> Resummation::FICIS(double b, double x1, double x2, double s, double qt, int mode) {
        std::vector<double> results;
        results.resize(3);

        results[0] = 1.0/(b*qt);
        results[1] = sqrt(2*b/M_PI/qt);
        results[2] = NonPert(b,sqrt(s),x1,x2)*Sudakov(b,sqrt(s))*CxFCxF(b,x1,x2,mode);
        
        return results;
    }

    double Resummation::FIC(double b, double x1, double x2, double s, double qt, int mode) {
        std::vector<double> results = FICIS(b,x1,x2,s,qt,mode);
        double t3 = p00+p02*pow(results[0],2)+p04*pow(results[0],4);
        return results[1]*t3*results[2];
    }

    double Resummation::FIS(double b, double x1, double x2, double s, double qt, int mode) {
        std::vector<double> results =FICIS(b,x1,x2,s,qt,mode);
        double t3 = q01*results[0]+q03*pow(results[0],3);
        return results[1]*t3*results[2];
    }
}





