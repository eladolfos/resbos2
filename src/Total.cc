#include "ResBos2.hh"
#include "Resummation.hh"
#include "Asymptotic.hh"
#include "Total.hh"
#include "Process.hh"
#include "Settings.hh"
#include "QCDConst.hh"
#include "Utility.hh"
#include "Pdf.hh"

namespace ResBos{
    Registrar Total::registrar("tot",Total::Create);

    // Initialize the Total class
    Total::Total(const IO::Settings &s, Process::Process *p) {
        process = p;
        gType = GridType::Tot;

        // Resummation related intialization
        SetAOrder(s.GetSetting<int>("AOrder"));
        SetBOrder(s.GetSetting<int>("BOrder"));
        SetCOrder(s.GetSetting<int>("COrder"));
        SetHOrder(s.GetSetting<int>("HOrder"));
        Q0 = s.GetSetting<double>("Q0");
        bMax = s.GetSetting<double>("bMax");
        SetC1(s.GetSetting<double>("C1")*QCD::B0);
        SetC1(s.GetSetting<double>("C2"));
        SetC1(s.GetSetting<double>("C3")*QCD::B0);
        
        std::string gees = s.GetSetting<std::string>("g");
        std::stringstream ss(gees);
        double i;
        while(ss>>i) {
            g.push_back(i);
            if(ss.peek() == ',' || ss.peek() == ' ') ss.ignore();
        }

        std::string nonPertStr = s.GetSetting<std::string>("NonPert");
        if(nonPertStr.compare("Gaussian") == 0) iNonPert = NonPertEnum::Gaussian;
        else if(nonPertStr.compare("BLNY") == 0) iNonPert = NonPertEnum::BLNY;
        else if(nonPertStr.compare("SIYY") == 0) iNonPert = NonPertEnum::SIYY;
        else throw std::runtime_error("Process: Invalid Non-pert function choice. Valid options can be found in the manual");

        // Asymptotic related intialization
        SetAsymOrder(s.GetSetting<int>("AsymOrder"));
        SetMuF(s.GetSetting<double>("muF"));
        SetMuR(s.GetSetting<double>("muR"));

        // Find W-A=0 points
        
    }

    std::vector<Conv> Total::GetNeededConvs() const{
        std::vector<Conv> neededGrids;
        if(GetAsymOrder()>1 || GetCOrder()>0) {
            neededGrids.push_back(Conv::C1);
            neededGrids.push_back(Conv::C1P1);
            if(GetAsymOrder()>2 || GetCOrder()>1) {
                neededGrids.push_back(Conv::C2);
                neededGrids.push_back(Conv::C1P1P1);
                neededGrids.push_back(Conv::C1P2);
            }
        }
        return neededGrids;
    }

    std::vector<double> Total::GetCalcCrossing(double Q, double qT, double y) {
        std::vector<double> res = GetResummation(Q,qT,y);
        std::vector<double> asym = GetAsymptotic(Q,qT,y);
        for(int i = 0; i < res.size(); i++) {
            res[i] -= asym[i];
        }
        return res;
    }

    using namespace std::placeholders;
    std::vector<double> Total::GetResummation(double Q, double qt, double y) {
        std::vector<double> resum(process->GetChannels()*2);

        // Ensure that the rapidity is in a physically allowed region
        if(fabs(y)>GetYMax(Q,qt)) return resum;

        // Calculate the partonic fractions
        double x1 = Q/process->ECM()*exp(y);
        double x2 = Q/process->ECM()*exp(-y);

        // Ensure that the partonic fractions are in a physically allowed region
        if(x1 > 1 || x2 > 1) return resum;

        // Loop over the different resummation Modes, for example symmetric vs asymmetric piece (could be parallelized)
        for(int resumMode = 0; resumMode < resum.size(); resumMode++) {
            double resTot = 0;
            // Preform integral over the zeros of the bessel function to improve numerical integration of an oscillating function
            int i;
            for(i = 0; i < nBesselJ; i++) {
                double dnlim = besselZero[i];
                double uplim = besselZero[i+1];
                auto FTransformFunc = std::function<double(double)>(std::bind(&Total::FTransform,this,_1,Q,qt,x1,x2,resumMode));
                Utility::Integrate FTransformInt(FTransformFunc);
                double res = FTransformInt.Adzint(dnlim,uplim,1E-8,1E-4,2,2);

                resTot += res;

                // Once the contribution is small compared to the total break out of loop and approximate the rest with an asymptotic form
                if(std::abs(res/resTot) < sudErr && i > 0) break;
            }

            // Calculate the remaining contribution for b->Infinity with an asymptotic form
            double bE = besselZero[i]/qt;
            double res = FTAsym(bE,x1,x2,Q*Q,qt,resumMode);
            resTot /= (2*qt*qt);
            resTot += res;

            // Calculate the Hard factor if CFG scheme at the scale muR
            double muR = GetC2()*Q;
            double HardPart = 1.0;
            if(GetScheme() == Scheme::CFG) HardPart = H(GetHOrder(),GetMuR());
            double coupl = process -> GetCoupling(Q);

            // Obtain the result in terms of pb instead of 1/GeV^2
            resum[resumMode] = resTot*coupl*QCD::hbarc2/pow(process->ECM(),2)*2*qt*HardPart;
        }

    }

    std::vector<double> GetAsymptotic(double,double,double) {

    }

    // The integrand to be Fourier Transformed
    double Total::FTransform(double eta, double Q, double qt, double x1, double x2, int mode) {
        double b = eta/qt;
        double nonPert = NonPert(b,Q,x1,x2);
        if(nonPert < 1E-16) return 0;

        double sud = Sudakov(b,Q);
        double cfcf = CxFCxF(b,x1,x2,mode);

        return eta*sud*cfcf*nonPert*Utility::BesJ0(eta);
    }

    // Calculation of Non-Pert functions. To add a new function, make sure to also add it to Enums.hh
    double Total::NonPert(double b, double Q, double x1, double x2) {
        double b2 = b*b;
        switch(iNonPert) {
            case NonPertEnum::Gaussian:
                return exp(-b2*g[0]);
            case NonPertEnum::BLNY:
                return exp(-b2*(g[0]+g[2]*log(100*x1*x2)+g[1]*log(Q/2.0/Q0)));
            case NonPertEnum::SIYY:
                double x0 = 0.01, lambda = 0.2;
                return exp(-(b2*(g[0]+g[2]*(pow(x0/x1,lambda)+pow(x0/x2,lambda)))+g[1]*log(b/GetBStar(b))*log(Q/Q0)));
        }
    }

    // Calculation of the perturbative Sudakov factor
    double Total::Sudakov(double b, double Q) {
        double bStar = GetBStar(b);

        double uplim = 2*log(GetC2()*Q);
        double dnlim = 2*log(GetC1()/bStar);

        auto SudFunc = std::function<double(double)>(std::bind(&Total::SudInt,this,_1,Q));
        Utility::Integrate SudIntegral(SudFunc);
        if(uplim > dnlim) return exp(-SudIntegral.Adzint(dnlim,uplim,1E-8,1E-4,2,2));
        else return exp(SudIntegral.Adzint(uplim,dnlim,1E-16,1E-8,2,2));
    }

    // Calculation of the perturbative Sudakov integrand
    double Total::SudInt(double logMu2, double Q) {
        double mu = sqrt(exp(logMu2));
        double alpi = pdf -> Alpi(mu);
        int nf = pdf -> NF(mu);

        double sQ = GetC2()*Q;
        double dlQ = log(sQ*sQ)-logMu2;
        return GetA(nf,alpi,GetC1())*dlQ+GetB(nf,alpi,GetC1(),GetC2());
    }

    double Total::GetA(int nf, double alpi, double C1) const {
        double logB0C1 = log(QCD::B0/C1);
        if(GetAOrder()==1) return alpi*GetA1();
        if(GetAOrder()==2) return alpi*(GetA1()+alpi*GetA2(nf));
        if(GetAOrder()==3) return alpi*(GetA1()+alpi*(GetA2(nf)+alpi*GetA3(nf)));
    }

    double Total::GetB(int nf, double alpi, double C1, double C2) const {
        double logB0C1 = log(QCD::B0/C1), logB0C2C1 = log(QCD::B0*C2/C1);
        if(GetBOrder()==1) return alpi*GetB1(nf);
        if(GetBOrder()==2) return alpi*(GetB1(nf)+alpi*GetB2(nf));
        if(GetBOrder()==3) return alpi*(GetB1(nf)+alpi*(GetB2(nf)+alpi*GetB3(nf)));
    }

    // Calculation of the convolution with the pdfs
    double Total::CxFCxF(double b, double x1, double x2, int mode) {
        double convPart1a, convPart2a, convPart1b, convPart2b;
        double bStar = GetBStar(b);
        double mu = GetC3()/bStar;
        double result1 = 0, result2 = 0;
        int nf = pdf -> NF(mu);

        // Needed for DYTot and other channels with interference
        Partons partons;
        if(mode < 2) partons = process -> GetPartons(0);
        else partons = process -> GetPartons(1);

        // Loop over the partons interacting
        for(auto parton : partons) {
            convPart1a = GetConvolution(parton.first,x1,mu,Conv::C);
            convPart2a = GetConvolution(parton.first,x2,mu,Conv::C);
            convPart1b = GetConvolution(parton.second,x2,mu,Conv::C);
            convPart2b = GetConvolution(parton.second,x1,mu,Conv::C);

            result1 += convPart1a*convPart1b;
            result2 += convPart2a*convPart2b;
            if(process -> GetInitState() == InitialState::gg) {
                if(GetCOrder() > 1) {
                    result1 += GetConvolution(parton.first,x1,mu,Conv::G1)*GetConvolution(parton.second,x2,mu,Conv::G1);
                    result2 += GetConvolution(parton.first,x2,mu,Conv::G1)* GetConvolution(parton.second,x1,mu,Conv::G1);
                }
            }
            if(parton.first==parton.second) {
                result1 /= 2.0;
                result2 /= 2.0;
            }
        }

        if(mode%2 == 0) return result1+result2;
        else return result1-result2;
    }

    // Asymptotic calculation for the Fourier Transform
    double Total::FTAsym(double b, double x1, double x2, double s, double qt, int mode) {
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

    // Helper function for the asymptotic calculation
    std::vector<double> Total::FICIS(double b, double x1, double x2, double s, double qt, int mode) {
        std::vector<double> results;
        results.resize(3);

        results[0] = 1.0/(b*qt);
        results[1] = sqrt(2*b/M_PI/qt);
        results[2] = NonPert(b,sqrt(s),x1,x2)*Sudakov(b,sqrt(s))*CxFCxF(b,x1,x2,mode);
        
        return results;
    }

    // Helper function for the asymptotic calculation
    double Total::FIC(double b, double x1, double x2, double s, double qt, int mode) {
        std::vector<double> results = FICIS(b,x1,x2,s,qt,mode);
        double t3 = p00+p02*pow(results[0],2)+p04*pow(results[0],4);
        return results[1]*t3*results[2];
    }

    // Helper function for the asymptotic calculation
    double Total::FIS(double b, double x1, double x2, double s, double qt, int mode) {
        std::vector<double> results =FICIS(b,x1,x2,s,qt,mode);
        double t3 = q01*results[0]+q03*pow(results[0],3);
        return results[1]*t3*results[2];
    }
}
