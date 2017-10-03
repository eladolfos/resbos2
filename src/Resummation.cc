#include "Resummation.hh"
#include "Process.hh"
#include "Settings.hh"
#include "Pdf.hh"
#include "Utility.hh"
#include "Variations.hh"
#include "Convolution.hh"

namespace Calc {
    using namespace std::placeholders;

    // Contain the first 59 zeroes of the Bessel funciton, plus a value close to 0 to start the integration at
    const int nBesselJ = 60;
    std::vector<double> besselZero = {1E-4,2.4048256,5.5200781,8.6537279,11.7915344,14.9309177,18.0710640,
        21.2116366,24.3524715,27.4934791,30.6346065,33.7758202,36.9170984,40.0584258,
        43.1997917,46.3411884,49.4826099,52.6240518,55.7655108,58.9069839,62.0484692,
        65.1899648,68.3314693,69.9022245,73.6145006,77.7560256,80.8975559,84.0390908,
        87.1806298,90.3221726,93.4637188,96.6052680,99.7468199,102.888374,106.029931,
        109.171490,112.313050,115.454613,118.596177,121.737742,124.879309,128.020877,
        131.162446,134.304017,137.445588,140.587160,143.728734,146.870308,150.011883,
        153.153458,156.295034,159.436611,162.578189,165.719767,168.861345,172.002924,
        175.144504,178.286084,181.427665,184.569246,187.710827};

    // Initialize the Resummation class
    Resummation::Resummation(Process::Process *p, IO::Settings *s) {
        process = p;
        partons1 = process -> GetIncoming(0);
        partons2 = process -> GetIncoming(1);
        AOrder = s->GetSetting<int>("AOrder");
        BOrder = s->GetSetting<int>("BOrder");
        COrder = s->GetSetting<int>("COrder");
        HOrder = s->GetSetting<int>("HOrder");
        Q0 = s->GetSetting<double>("Q0");
        bMax = s->GetSetting<double>("bMax");
        C1 = s->GetSetting<double>("C1")*QCD::B0;
        C2 = s->GetSetting<double>("C2");
        C3 = s->GetSetting<double>("C3")*QCD::B0;
        
        std::string gees = s -> GetSetting<std::string>("g");
        std::stringstream ss(gees);
        double i;
        while(ss>>i) {
            g.push_back(i);
            if(ss.peek() == ',' || ss.peek() == ' ') ss.ignore();
        }

        std::string nonPertStr = s -> GetSetting<std::string>("NonPert");
        if(nonPertStr.compare("Gaussian") == 0) iNonPert = NonPertEnum::Gaussian;
        else if(nonPertStr.compare("BLNY") == 0) iNonPert = NonPertEnum::BLNY;
        else if(nonPertStr.compare("SIYY") == 0) iNonPert = NonPertEnum::SIYY;
        else throw std::runtime_error("Process: Invalid Non-pert function choice. Valid options can be found in the manual");
    }

    void Resummation::TestBSpace() {
        std::ofstream output("BSpace.out");
        double b, Q = 91.18, x1=Q/8000, x2=Q/8000;
        for(int i = 0; i < 300; i++) {
            b = exp(-(double)i/25.0);
            double nonPert = NonPert(b,Q,x1,x2);

            double sud = Sudakov(b,Q);
            double cfcf = CxFCxF(b,x1,x2,0);
            double eta = b*4;

            output << std::scientific << std::setprecision(3);
            output << b << "\t" <<  eta*sud*cfcf*nonPert*Utility::BesJ0(eta) << std::endl;
        }
        output.close();
    }

    std::function<double(double*,double)> Resummation::GetXSect() {
        auto func = [this](double *x, double wgt) {return XSect(x,wgt); };
        return func;
    }

    std::mutex test;
    double Resummation::XSect(double *x, double wgt) {
        std::vector<double> Point(6);
        std::vector<TLorentzVector> momenta;
        double PSwt = process -> ps.Wresph(x,2.5,Point,momenta);
        double bMin = 1E-6, bMax = 2;
        Point[5] = bMin+(bMax-bMin)*x[5];
        double wgtB = (bMax-bMin);
//        Point[5] = bMin*pow(bMax/bMin,x[5]);
//        double wgtB = Point[5]*log(bMax/bMin);
        double Q = Point[0], qt = Point[1], y = Point[2], b = Point[5];
        if(qt > Q) return 0;
        if(2.4 < std::abs(y)) return 0;
        if(momenta[1].Pt() < 20 || momenta[2].Pt() < 20) return 0;
        if(fabs(momenta[1].Rapidity()) > 2.4 || fabs(momenta[2].Rapidity()) > 2.4) return 0;
        if(PSwt == 0) return 0;
        std::vector<double> resum = GetResummationVegas(Q,qt,y,b);
        std::vector<double> MEPoint = {Q, Point[3], Point[4]};
        double MEwt = process -> ME(MEPoint,resum);
        if(process -> WriteHist()) {
            double theta = acos(tanh((momenta[1].Eta()-momenta[2].Eta())/2.0));
            double phiStar = tan((M_PI-momenta[1].DeltaPhi(momenta[2]))/2.0)*sin(theta);
            process -> FillHist(0,qt,MEwt*PSwt*wgt*wgtB);
            process -> FillHist(2,b*qt,MEwt*PSwt*wgt*wgtB/Utility::BesJ0(b*qt));
            process -> FillHist(3,phiStar,MEwt*PSwt*wgt*wgtB);
            for(int i = 0; i < process -> GetVariations().size(); i++) {
                std::vector<double> resumVar = GetResummationVegasVar(Q,qt,y,b,process -> GetVariation(i));
                double MEwtVar = process -> ME(MEPoint, resumVar);
                process -> FillHist(i+4,qt,MEwtVar*PSwt*wgt*wgtB);
            }
        }

        return MEwt*PSwt*wgtB;
    }

    // Driver function to get Resummation piece
    std::vector<double> Resummation::GetResummation(double Q, double qt, double y) {
        std::vector<double> resum = {0,0,0,0};

        // Ensure that the rapidity is in a physically allowed region
        if(fabs(y)>process -> GetYMax(Q,qt)) return resum;

        // Calculate the partonic fractions
        double x1 = Q/process->ECM()*exp(y);
        double x2 = Q/process->ECM()*exp(-y);

        // Ensure that the partonic fractions are in a physically allowed region
        if(x1 > 1 || x2 > 1) return resum;

        // Loop over the different resummation Modes, for example symmetric vs asymmetric piece
        for(int resumMode = 0; resumMode < 4; resumMode++) {
            double resTot = 0;
            // Preform integral over the zeros of the bessel function to improve numerical integration of an oscillating function
            int i;
            for(i = 0; i < nBesselJ; i++) {
                double dnlim = besselZero[i];
                double uplim = besselZero[i+1];
                auto FTransformFunc = std::function<double(double)>(std::bind(&Resummation::FTransform,this,_1,Q,qt,x1,x2,resumMode));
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
            double muR = C2*Q;
            double HardPart = 1.0;
            if(process->GetScheme() == Scheme::CFG) HardPart = process -> H(HOrder,muR);
            double coupl = process -> GetCoupling(Q);

            // Obtain the result in terms of pb instead of 1/GeV^2
            resum[resumMode] = resTot*coupl*QCD::hbarc2/pow(process->ECM(),2)*2*qt*HardPart;
        }
    }

    // Similar to above but for use in Vegas to also do b-space
    std::vector<double> Resummation::GetResummationVegas(double Q, double qt, double y, double b) {
        std::vector<double> resum = {0,0,0,0};

        // Ensure that the rapidity is in a physically allowed region
        if(fabs(y)>process -> GetYMax(Q,qt)) return resum;

        // Calculate the partonic fractions
        double x1 = Q/process->ECM()*exp(y);
        double x2 = Q/process->ECM()*exp(-y);

        // Ensure that the partonic fractions are in a physically allowed region
        if(x1 > 1 || x2 > 1) return resum;

        // Loop over the different resummation Modes, for example symmetric vs asymmetric piece
        std::vector<double> resTot = FTransformVec(qt*b,Q,qt,x1,x2);

        // Calculate the Hard factor if CFG scheme at the scale muR
        double muR = C2*Q;
        double HardPart = 1.0;
        if(process->GetScheme() == Scheme::CFG) HardPart = process -> H(HOrder,muR);
        double coupl = process -> GetCoupling(Q);

        // Obtain the result in terms of pb instead of 1/GeV^2
        for(int i = 0; i < resum.size(); i++) resum[i] = resTot[i]*coupl*QCD::hbarc2/pow(process->ECM(),2)*HardPart;

        return resum;
    }

    // Similar to above but for the variations
    std::vector<double> Resummation::GetResummationVegasVar(double Q, double qt, double y, double b,Variation* var) {
        std::vector<double> resum = {0,0,0,0};

        // Ensure that the rapidity is in a physically allowed region
        if(fabs(y)>process -> GetYMax(Q,qt)) return resum;

        // Calculate the partonic fractions
        double x1 = Q/process->ECM()*exp(y);
        double x2 = Q/process->ECM()*exp(-y);

        // Ensure that the partonic fractions are in a physically allowed region
        if(x1 > 1 || x2 > 1) return resum;

        // Loop over the different resummation Modes, for example symmetric vs asymmetric piece
        std::vector<double> resTot = FTransformVecVar(qt*b,Q,qt,x1,x2,var);

        // Calculate the Hard factor if CFG scheme at the scale muR
        double muR = C2*Q;
        double HardPart = 1.0;
        if(process->GetScheme() == Scheme::CFG) HardPart = process -> H(HOrder,muR);
        double coupl = process -> GetCoupling(Q);

        // Obtain the result in terms of pb instead of 1/GeV^2
        for(int i = 0; i < resum.size(); i++) resum[i] = resTot[i]*coupl*QCD::hbarc2/pow(process->ECM(),2)*HardPart;

        return resum;
    }

    // Similar to above but for use in Vegas to also do b-space
    double Resummation::GetResummationVegasTest(double Q, double qt, double y, double b) {
        double resum = 0;

        // Ensure that the rapidity is in a physically allowed region
        if(fabs(y)>process -> GetYMax(Q,qt)) return resum;

        // Calculate the partonic fractions
        double x1 = Q/process->ECM()*exp(y);
        double x2 = Q/process->ECM()*exp(-y);

        // Ensure that the partonic fractions are in a physically allowed region
        if(x1 > 1 || x2 > 1) return resum;

        // Loop over the different resummation Modes, for example symmetric vs asymmetric piece
        for(int resumMode = 0; resumMode < 1; resumMode++) {
            double resTot = FTransform(b*qt,Q,qt,x1,x2,resumMode)/qt;

            // Calculate the Hard factor if CFG scheme at the scale muR
            double muR = C2*Q;
            double HardPart = 1.0;
            if(process->GetScheme() == Scheme::CFG) HardPart = process -> H(HOrder,muR);
            double coupl = process -> GetCoupling(Q);

            // Obtain the result in terms of pb instead of 1/GeV^2
            resum = resTot*coupl*QCD::hbarc2/pow(process->ECM(),2)*HardPart;
        }

        return resum;
    }

    // The integrand to be Fourier Transformed returning a vector
    std::vector<double> Resummation::FTransformVec(double eta, double Q, double qt, double x1, double x2) {
        std::vector<double> result = {0,0,0,0};
        double b = eta/qt;
        double nonPert = NonPert(b,Q,x1,x2);
        if(nonPert < 1E-16) return result;

        double sud = Sudakov(b,Q);
        std::vector<double> cfcf = CxFCxFVec(b,x1,x2);
        for(int i = 0; i < result.size(); i++) result[i] = eta*sud*cfcf[i]*nonPert*Utility::BesJ0(eta);

        return result;
    }

    // The integrand to be Fourier Transformed returning a vector for scale or PDF variation
    std::vector<double> Resummation::FTransformVecVar(double eta, double Q, double qt, double x1, double x2, Variation* var) {
        std::vector<double> result = {0,0,0,0};
        double b = eta/qt;
        double nonPert = NonPert(b,Q,x1,x2);
        if(nonPert < 1E-16) return result;

        double sud = SudakovVar(b,Q,var);
        std::vector<double> cfcf = CxFCxFVecVar(b,x1,x2,var);
        for(int i = 0; i < result.size(); i++) result[i] = eta*sud*cfcf[i]*nonPert*Utility::BesJ0(eta);
        return result;
    }

    // The integrand to be Fourier Transformed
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
                return exp(-(b2*(g[0]+g[2]*(pow(x0/x1,lambda)+pow(x0/x2,lambda)))+g[1]*log(b/GetBStar(b))*log(Q/Q0)));
        }
    }

    // Calculation of the perturbative Sudakov factor
    double Resummation::Sudakov(double b, double Q) {
        double bStar = GetBStar(b);

        double uplim = 2*log(C2*Q);
        double dnlim = 2*log(C1/bStar);

        auto SudFunc = std::function<double(double)>(std::bind(&Resummation::SudInt,this,_1,Q));
        Utility::Integrate SudIntegral(SudFunc);
        if(uplim > dnlim) return exp(-SudIntegral.Adzint(dnlim,uplim,1E-8,1E-4,2,2));
        else return exp(SudIntegral.Adzint(uplim,dnlim,1E-16,1E-8,2,2));
    }

    // Calculation of the perturbative Sudakov factor
    double Resummation::SudakovVar(double b, double Q, Variation* var) {
        double bStar = GetBStar(b);

        double uplim = 2*log(var -> GetC2()*Q);
        double dnlim = 2*log(var -> GetC1()/bStar);

        auto SudFunc = std::function<double(double)>(std::bind(&Resummation::SudIntVar,this,_1,Q,var));
        Utility::Integrate SudIntegral(SudFunc);
        if(uplim > dnlim) return exp(-SudIntegral.Adzint(dnlim,uplim,1E-8,1E-4,2,2));
        else return exp(SudIntegral.Adzint(uplim,dnlim,1E-16,1E-8,2,2));
    }

    // Calculation of the perturbative Sudakov integrand
    double Resummation::SudInt(double logMu2, double Q) {
        double mu = sqrt(exp(logMu2));
        double alpi = process -> pdf -> Alpi(mu);
        int nf = process -> pdf -> NF(mu);

        double sQ = C2*Q;
        double dlQ = log(sQ*sQ)-logMu2;
        return GetA(nf,alpi,C1)*dlQ+GetB(nf,alpi,C1,C2);
    }

    // Calculation of the perturbative Sudakov integrand
    double Resummation::SudIntVar(double logMu2, double Q, Variation *var) {
        double mu = sqrt(exp(logMu2));
        double alpi = process -> pdf -> Alpi(mu);
        int nf = process -> pdf -> NF(mu);

        double sQ = var -> GetC2()*Q;
        double dlQ = log(sQ*sQ)-logMu2;
        return GetA(nf,alpi,var -> GetC1())*dlQ+GetB(nf,alpi,var -> GetC1(), var -> GetC2());
    }

    double Resummation::GetA(int nf, double alpi, double C1) {
        double logB0C1 = log(QCD::B0/C1);
        if(AOrder==1) return alpi*process->GetA1();
        if(AOrder==2) return alpi*(process->GetA1()+alpi*process->GetA2(nf,logB0C1));
        if(AOrder==3) return alpi*(process->GetA1()+alpi*(process->GetA2(nf,logB0C1)+alpi*process->GetA3(nf,logB0C1)));
    }

    double Resummation::GetB(int nf, double alpi, double C1, double C2) {
        double logB0C1 = log(QCD::B0/C1), logB0C2C1 = log(QCD::B0*C2/C1);
        if(BOrder==1) return alpi*process->GetB1(nf,logB0C2C1);
        if(BOrder==2) return alpi*(process->GetB1(nf,logB0C2C1)+alpi*process->GetB2(nf,logB0C2C1,logB0C1,C2));
        if(BOrder==3) return alpi*(process->GetB1(nf,logB0C2C1)+alpi*(process->GetB2(nf,logB0C2C1,logB0C1,C2)+alpi*process->GetB3(nf,logB0C2C1,logB0C1,C2)));
    }

    // Calculation of the convolution with the pdfs
    double Resummation::CxFCxF(double b, double x1, double x2, int mode) {
        double convPart1a, convPart2a, convPart1b, convPart2b;
        double bStar = GetBStar(b);
        double mu = C3/bStar;
        //if(mu < 1.3) mu = 1.3;
        double result1 = 0, result2 = 0;
        int nf = process -> pdf -> NF(mu);

        // Needed for DYTot and other channels with interference
        Partons partons;
        if(mode < 2) partons = partons1;
        else partons = partons2;

        // Loop over the partons interacting
        for(auto parton : partons) {
            convPart1a = process -> GetConvolution(parton.first,x1,mu,Conv::C);
            convPart2a = process -> GetConvolution(parton.first,x2,mu,Conv::C);
            convPart1b = process -> GetConvolution(parton.second,x2,mu,Conv::C);
            convPart2b = process -> GetConvolution(parton.second,x1,mu,Conv::C);

            result1 += convPart1a*convPart1b;
            result2 += convPart2a*convPart2b;
            if(process -> GetInitState() == InitialState::gg) {
                if(COrder > 1) {
                    result1 += process -> GetConvolution(parton.first,x1,mu,Conv::G1) * process -> GetConvolution(parton.second,x2,mu,Conv::G1);
                    result2 += process -> GetConvolution(parton.first,x2,mu,Conv::G1) * process -> GetConvolution(parton.second,x1,mu,Conv::G1);
                }
                result1 /= 2.0;
                result2 /= 2.0;
            }
        }

        if(mode%2 == 0) return result1+result2;
        else return result1-result2;
    }

    // Calculation of the convolution with the pdfs returning a vector
    std::vector<double> Resummation::CxFCxFVec(double b, double x1, double x2) {
        double convPart1a, convPart2a, convPart1b, convPart2b;
        double bStar = GetBStar(b);
        double mu = C3/bStar;
        //if(mu < 1.3) mu = 1.3;
        int nf = process -> pdf -> NF(mu);

        std::vector<double> results;
        for(int mode = 0; mode < 2; mode++) {
            double result1 = 0, result2 = 0;
            // Needed for DYTot and other channels with interference
            Partons partons;
            if(mode < 1) partons = partons1;
            else partons = partons2;

            // Loop over the partons interacting
            for(auto parton : partons) {
                convPart1a = process -> GetConvolution(parton.first,x1,mu,Conv::C);
                convPart2a = process -> GetConvolution(parton.first,x2,mu,Conv::C);
                convPart1b = process -> GetConvolution(parton.second,x2,mu,Conv::C);
                convPart2b = process -> GetConvolution(parton.second,x1,mu,Conv::C);

                result1 += convPart1a*convPart1b;
                result2 += convPart2a*convPart2b;
                if(process -> GetInitState() == InitialState::gg) {
                    if(COrder > 1) {
                        result1 += process -> GetConvolution(parton.first,x1,mu,Conv::G1) * process -> GetConvolution(parton.second,x2,mu,Conv::G1);
                        result2 += process -> GetConvolution(parton.first,x2,mu,Conv::G1) * process -> GetConvolution(parton.second,x1,mu,Conv::G1);
                    }
                    result1 /= 2.0;
                    result2 /= 2.0;
                }
            }
            results.push_back(result1+result2);
            results.push_back(result1-result2);
        }
        return results;
    }

    // Calculation of the convolution with the pdfs returning a vector for variations
    std::vector<double> Resummation::CxFCxFVecVar(double b, double x1, double x2, Variation *var) {
        double convPart1a, convPart2a, convPart1b, convPart2b;
        double bStar = GetBStar(b);
        double mu = C3/bStar;
        //if(mu < 1.3) mu = 1.3;
        int nf = process -> pdf -> NF(mu);

        std::vector<double> results;
        for(int mode = 0; mode < 2; mode++) {
            double result1 = 0, result2 = 0;
            // Needed for DYTot and other channels with interference
            Partons partons;
            if(mode < 1) partons = partons1;
            else partons = partons2;

            // Loop over the partons interacting
            for(auto parton : partons) {
                convPart1a = var -> GetConv() -> GetConv(parton.first,x1,mu,Conv::C);
                convPart2a = var -> GetConv() -> GetConv(parton.first,x2,mu,Conv::C);
                convPart1b = var -> GetConv() -> GetConv(parton.second,x2,mu,Conv::C);
                convPart2b = var -> GetConv() -> GetConv(parton.second,x1,mu,Conv::C);

                result1 += convPart1a*convPart1b;
                result2 += convPart2a*convPart2b;
                if(process -> GetInitState() == InitialState::gg) {
                    if(COrder > 1) {
                        result1 += var -> GetConv() -> GetConv(parton.first,x1,mu,Conv::G1) * var -> GetConv() -> GetConv(parton.second,x2,mu,Conv::G1);
                        result2 += var -> GetConv() -> GetConv(parton.first,x2,mu,Conv::G1) * var -> GetConv() -> GetConv(parton.second,x1,mu,Conv::G1);
                    }
                    result1 /= 2.0;
                    result2 /= 2.0;
                }
            }
            results.push_back(result1+result2);
            results.push_back(result1-result2);
        }
        return results;
    }

    // Asymptotic calculation for the Fourier Transform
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

    // Helper function for the asymptotic calculation
    std::vector<double> Resummation::FICIS(double b, double x1, double x2, double s, double qt, int mode) {
        std::vector<double> results;
        results.resize(3);

        results[0] = 1.0/(b*qt);
        results[1] = sqrt(2*b/M_PI/qt);
        results[2] = NonPert(b,sqrt(s),x1,x2)*Sudakov(b,sqrt(s))*CxFCxF(b,x1,x2,mode);
        
        return results;
    }

    // Helper function for the asymptotic calculation
    double Resummation::FIC(double b, double x1, double x2, double s, double qt, int mode) {
        std::vector<double> results = FICIS(b,x1,x2,s,qt,mode);
        double t3 = p00+p02*pow(results[0],2)+p04*pow(results[0],4);
        return results[1]*t3*results[2];
    }

    // Helper function for the asymptotic calculation
    double Resummation::FIS(double b, double x1, double x2, double s, double qt, int mode) {
        std::vector<double> results =FICIS(b,x1,x2,s,qt,mode);
        double t3 = q01*results[0]+q03*pow(results[0],3);
        return results[1]*t3*results[2];
    }
}





