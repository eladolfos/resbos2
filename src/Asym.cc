#include "Process.hh"
#include "Utility.hh"
#include "TMinuit.h"

enum Convolution {nFi=0,nFj,
                  nP1Fi,nP1Fj,
                  nC1Fi,nC1Fj,
                  nP2Fi,nP2Fj,
                  nP1P1Fi,nP1P1Fj,
                  nC1P1Fi,nC1P1Fj,
                  nP1P1P1Fi,nP1P1P1Fj,
                  nC1P1P1Fi,nC1P1P1Fj,
                  nC2Fi,nC2Fj,
                  nC1P2Fi,nC1P2Fj,
                  nC2P1Fi,nC2P1Fj,
                  nP3Fi,nP3Fj,
                  nP2P1Fi,nP2P1Fj,
                  nP1P2Fi,nP1P2Fj};

// Driver code for preforming the asymptotic calculation piece
std::vector<double> Process::Asym(std::vector<double> Point, Hoppet *h) {
    std::vector<double> asym(nModesAsym);
    double Q, Qt, y, y2, Pj;

    if(HasJet){
       Pj = Point[0];
       Qt = Point[1];
       y = Point[2];
       y2 = Point[3];
    } else {
        Q = Point[0];
        Qt = Point[1];
        y = Point[2];
        double yMax = YMaximum(Q,Qt);
        if(std::abs(y) > yMax) return asym;
    }

    double x1, x2;

    if(HasJet){
        x1 = (sqrt(mB*mB+Pj*Pj)*exp(y2) + Pj*exp(y))/ECM;
        x2 = (sqrt(mB*mB+Pj*Pj)*exp(-y2) + Pj*exp(-y))/ECM;
        Q = sqrt(x1*x2)*ECM;
    }else if(kinCorr == 0) {
        x1 = Q/ECM*exp(y);
        x2 = Q/ECM/exp(y);
    } else if(kinCorr == 1) {
        x1 = sqrt(Q*Q+Qt*Qt)/ECM*exp(y);
        x2 = sqrt(Q*Q+Qt*Qt)/ECM/exp(y);
    }

    if(x1 > 1 || x2 > 1) {
        return asym;
    }

    double amu = C4*Q;

    asym = GetAsym(x1,x2,amu,Qt,h);
    SetCoupling(Q);
    for(int i = 0; i < nModesAsym; i++) asym[i] *= hbarc2*pdf->Alpi(amu)/Qt/ECM/ECM*coupl;
    if(nModesAsym > 1 && std::abs(asym[1]/asym[0]) < 1E-16) asym[1] = 0; // Set asym[1] to 0 if numerical calculation results in a very small non-zero result
    return asym;
}

double Process::AsymTest(double qt, int order) {
    AOrder = order;
    std::vector<double> Point = {90, qt, 0};
    std::vector<double> result = Asym(Point,hoppet);
    return result[0];
}

std::vector<double> a2, a3;
double Process::testAsym() {
    mode = "Asym";
    double x = 0.011398524999;
    //double xTest = 1.125E-2;
    //double amu=90;
    //std::cout << pdf -> Apdf(2,xTest,amu) << " " << P2ConvF(2,xTest,amu,hoppet) << " " << P1P1ConvF(2,xTest,amu,hoppet) << " " << C1P1ConvF(2,xTest,amu,hoppet) << " " << C1ConvF(2,xTest,amu) << " " << P1ConvF(2,xTest,amu,hoppet) << std::endl;
    //double dlnQ = 2*log(90.00/10);
    //std::cout << P2ConvF(1, 0.011398524999, 91.19, hoppet) << std::endl;
    //std::cout << P2ConvF(2, 0.011398524999, 91.19, hoppet) << std::endl;
    //std::cout << P2ConvF(3, 0.011398524999, 91.19, hoppet) << std::endl;
    //std::cout << P2ConvF(4, 0.011398524999, 91.19, hoppet) << std::endl;
    //std::cout << P2ConvF(5, 0.011398524999, 91.19, hoppet) << std::endl;
    std::vector<double> Convs = CalcConvolutionTerms(2, -2, x, x, 91.19,hoppet);
    double Fi = Convs[nFi];
    double Fj = Convs[nFj];
    double P1Fi = Convs[nP1Fi];
    double P1Fj = Convs[nP1Fj];
    double P2Fi = Convs[nP2Fi];
    double P2Fj = Convs[nP2Fj];
    double P1P1Fi = Convs[nP1P1Fi];
    double P1P1Fj = Convs[nP1P1Fj];
    double P1P1P1Fi = Convs[nP1P1P1Fi];
    double P1P1P1Fj = Convs[nP1P1P1Fj];
    double C1Fi = Convs[nC1Fi];
    double C1Fj = Convs[nC1Fj];
    double C1P1Fi = Convs[nC1P1Fi];
    double C1P1Fj = Convs[nC1P1Fj];
    //std::cout << Fi << "\t" << Fj << "\t" << P1Fi << "\t" << P1Fj << "\t" << P2Fi << "\t" << P2Fj << std::endl;
    //std::cout << P1P1Fi << "\t" << P1P1Fj << "\t" << P1P1P1Fi << "\t" << P1P1P1Fj << "\t" << C1Fi << "\t" << C1Fj << "\t" << C1P1Fi << "\t" << C1P1Fj << std::endl;
    //std::cout << pdf->Apdf(2,x,91.19) << "\t" << pdf->Apdf(-2,x,91.19) << "\t" << P1ConvF(2,x,91.19,hoppet) << "\t" << P1ConvF(-2,x,91.19,hoppet) << "\t" << P2ConvF(2,x,91.19,hoppet) << "\t" << P2ConvF(-2,x,91.19,hoppet) << std::endl;
    //std::cout << P1P1ConvF(2,x,91.19,hoppet) << "\t" << P1P1ConvF(-2,x,91.19,hoppet) << "\t" << P1P1P1ConvF(2,x,91.19,hoppet) << "\t" << P1P1P1ConvF(-2,x,91.19,hoppet) << "\t" << C1ConvF(2,x,91.19) << "\t" << C1ConvF(-2,x,91.19) << "\t" << C1P1ConvF(2,x,91.19,hoppet) << "\t" << C1P1ConvF(-2,x,91.19,hoppet) << std::endl;
    //Convs = CalcConvolutionTerms(2, -2, xTest, xTest, 91.19,hoppet);
    //std::cout << "1C1: " << C11(Convs) << std::endl;
    //std::cout << "1C0: " << C10(5,Convs) << std::endl;
    //std::cout << "2C3: " << C23(Convs) << std::endl;
    //std::cout << "2C2: " << C22(5,Convs) << std::endl;
    //std::cout << "2C1: " << C21(5,Convs) << std::endl;
    //std::cout << "2C0: " << C20(5,Convs) << std::endl;
    //std::cout << "3C5: " << C35(Convs) << std::endl;
    //std::cout << "3C4: " << C34(5,Convs) << std::endl;
    //std::cout << "3C3: " << C33(5,Convs) << std::endl;
    //std::cout << "3C2: " << C32(5,Convs) << std::endl;
    //std::cout << "3C1: " << C31(5,Convs) << std::endl;
    //std::cout << "3C0: " << C30(5,Convs) << std::endl;
    //std::cout << "a_s tot: " << (C11(Convs)*dlnQ+C10(5,Convs))*pdf->Alpi(90.00) << std::endl;
    //std::cout << "a_s^2 tot: " << (C23(Convs)*pow(dlnQ,3)
    //                              +C22(5,Convs)*pow(dlnQ,2)
    //                              +C21(5,Convs)*dlnQ
    //                              +C20(5,Convs))*pow(pdf->Alpi(90.00),2) << std::endl;
    //std::cout << "a_s^3 tot: " << (C35(Convs)*pow(dlnQ,5)
    //                              +C34(5,Convs)*pow(dlnQ,4)
    //                              +C33(5,Convs)*pow(dlnQ,3)
    //                              +C32(5,Convs)*pow(dlnQ,2)
    //                              +C31(5,Convs)*dlnQ
    //                              +C30(5,Convs))*pow(pdf->Alpi(90.00),3) << std::endl;
    std::vector<double> Point {90.00, 1.004, 0};
    std::vector<double> qtList = {0.09106,0.1006,0.1112,0.1229,0.1358,0.1501,0.1659,0.1834,0.2027,0.224,0.2475,0.2736,0.3023,0.3341,0.3693,0.4081,0.451,0.4985,0.5509,0.6088,0.6729,0.7436,0.8218,0.9083,1.004,1.109,1.226,1.355,1.497,1.655,1.829,2.021,2.234,2.469,2.729,3.016,3.333,3.683,4.071,4.499,4.972,5.495,6.073,6.711,7.417,8.197,9.059,10.01,11.06,12.23,13.51,14.94,16.51,18.24,19.56,20.16,21.73,22.28,23.87,24.63,25.49,26.34,26.8,27.22,28.0,28.45,29.0,29.56,29.75,30.08,30.75,31.48,32.0,32.46,32.75,33.24,34,34.5,35,36.74,37.25,38,39,40.6,41,42,43,44.87,45,46,47,48,49.59,50,51,52,53,54.81,56,58,60.57,66.94,73.98,81.76,90.36,99.86,110.4,120,130,140,150,160,170,180,190,200,210,220,230,240,250,260,270,280,290,300};
    std::cout << std::setprecision(6) << std::fixed;
    int temp = AOrder;
    for(int i = 0; i < qtList.size(); i++) {
        Point[1] = qtList[i];
        AOrder = 1;
        std::vector<double> LO = Asym(Point,hoppet);
        AOrder = 2;
        std::vector<double> NLO = Asym(Point,hoppet);
        AOrder = 3;
        std::vector<double> NNLO = Asym(Point,hoppet);
        std::cout << Point[1] << "\t" << LO[0] << "\t" << NLO[0] << "\t" << NNLO[0] << "\t" << NLO[0]/LO[0] << "\t" << NNLO[0]/NLO[0] << std::endl;
    }
    auto boundAsym = std::function<double(double)>(std::bind(&Process::AsymTest,this,std::placeholders::_1,2));
    Integrate intAsym(boundAsym);
    auto boundAsym2 = std::function<double(double)>(std::bind(&Process::AsymTest,this,std::placeholders::_1,3));
    Integrate intAsym2(boundAsym2);
    std::vector<double> binEdges = {2,4,6,8,10,13,16,20,25,30,37,45,55,65,75,85,105,150,200,900};
    for(int i = 1; i < binEdges.size(); i++) {
        a2.push_back(intAsym.AdaptiveIntegrate(binEdges[i-1], binEdges[i],1E-16,1E-8,0));
        a3.push_back(intAsym2.AdaptiveIntegrate(binEdges[i-1], binEdges[i],1E-16,1E-8,0));
    }
    FitKFactor();
    AOrder = temp;
}

void chi2kFactor(int &npar, double *deriv, double &f, double par[], int flag) {
    std::vector<double> binEdges = {2,4,6,8,10,13,16,20,25,30,37,45,55,65,75,85,105,150,200,900};
    std::vector<double> kFactor = {0.273435,0.698842,0.815167,0.888203,0.942259,0.991114,1.01233,1.04393,1.05822,1.06559,1.06611,1.07351,1.06705,1.07777,1.06778,1.07852,1.07928,1.08352,1.08637};
    double chi2 = 0;
    for(int i = 1; i < binEdges.size(); i++) {
        chi2 += pow((a3[i]+par[0]*(binEdges[i]-binEdges[i-1])+par[1]*pow(binEdges[i]-binEdges[i-1],3)/3.0)/(a2[i]+par[2]*(binEdges[i]-binEdges[i-1])+par[3]*pow(binEdges[i]-binEdges[i-1],3)/3.0)-kFactor[i-1],2);
    }
    f = chi2;
}

void Process::FitKFactor() {
    int nparms = 4;
    TMinuit minuit(nparms);
    minuit.SetFCN(chi2kFactor);

    double par[nparms];
    double stepSize[nparms];
    double minVal[nparms];
    double maxVal[nparms];
    std::string parName[nparms];

    std::cout << "Initializing minuit" << std::endl;
    for(int i = 0; i < nparms; i++) {
        par[i] = 1;
        stepSize[i] = 0.1;
        minVal[i] = -999999;
        maxVal[i] = 999999;
        parName[i] = "param" + i;
    }

    for(int i = 0; i < nparms; i++) {
        minuit.DefineParameter(i, parName[i].c_str(),
                par[i], stepSize[i], minVal[i], maxVal[i]);
    }

    std::cout << "Fitting..." << std::endl;
    do {
        minuit.Migrad();
        std::cout << minuit.GetStatus() << std::endl;
    } while(minuit.GetStatus() == 4);

    std::cout << "Fitting complete" << std::endl;
    double output[nparms], err[nparms];

    for(int i = 0; i < nparms; i++) {
        minuit.GetParameter(i, output[i], err[i]);
        std::cout << parName[i] << "\t" << output[i] << " +/- " << err[i] << std::endl;
    }
    std::vector<double> binEdges = {2,4,6,8,10,13,16,20,25,30,37,45,55,65,75,85,105,150,200,900};
    std::vector<double> kFactor = {0.273435,0.698842,0.815167,0.888203,0.942259,0.991114,1.01233,1.04393,1.05822,1.06559,1.06611,1.07351,1.06705,1.07777,1.06778,1.07852,1.07928,1.08352,1.08637};
    for(int i = 1; i < binEdges.size(); i++) {
        std::cout << binEdges[i-1] << "\t" << binEdges[i] << "\t" << (a3[i]+output[0]*(binEdges[i]-binEdges[i-1])+output[1]*pow(binEdges[i]-binEdges[i-1],3)/3.0)/(a2[i]+output[2]*(binEdges[i]-binEdges[i-1])+output[3]*pow(binEdges[i]-binEdges[i-1],3)/3.0) << "\t" << kFactor[i-1] << std::endl;
    }
};

std::vector<double> Process::CalcConvolutionTerms(int i, int j, double x1, double x2, double Q, Hoppet *h) {
    std::vector<double> results;
    results.push_back(pdf -> Apdf(i,x1,Q,set));
    results.push_back(pdf -> Apdf(j,x2,Q,set));
    results.push_back(P1ConvF(i,x1,Q,h));
    results.push_back(P1ConvF(j,x2,Q,h));
    if(AOrder > 1) {
        results.push_back(GetC1ConvF(i,x1,Q));
        results.push_back(GetC1ConvF(j,x2,Q));
        results.push_back(P2ConvF(i,x1,Q,h));
        results.push_back(P2ConvF(j,x2,Q,h));
        results.push_back(P1P1ConvF(i,x1,Q,h));
        results.push_back(P1P1ConvF(j,x2,Q,h));
        results.push_back(GetC1P1ConvF(i,x1,Q));
        results.push_back(GetC1P1ConvF(j,x2,Q));
        if(AOrder > 2) {
            results.push_back(P1P1P1ConvF(i,x1,Q,h));
            results.push_back(P1P1P1ConvF(j,x2,Q,h));
            results.push_back(GetC1P1P1ConvF(i,x1,Q));
            results.push_back(GetC1P1P1ConvF(j,x2,Q));
            results.push_back(GetC2ConvF(i,x1,Q));
            results.push_back(GetC2ConvF(j,x2,Q));
            results.push_back(GetC1P2ConvF(i,x1,Q));
            results.push_back(GetC1P2ConvF(j,x2,Q));
            results.push_back(GetC2P1ConvF(i,x1,Q));
            results.push_back(GetC2P1ConvF(j,x2,Q));
            results.push_back(P3ConvF(i,x1,Q,h));
            results.push_back(P3ConvF(j,x2,Q,h));
            results.push_back(P2P1ConvF(i,x1,Q,h));
            results.push_back(P2P1ConvF(j,x2,Q,h));
            results.push_back(P1P2ConvF(i,x1,Q,h));
            results.push_back(P1P2ConvF(j,x2,Q,h));
        }
    }


    return results;
}

double Process::C11(std::vector<double> Convs) {
    return 2*A1Coeff*Convs[nFi]*Convs[nFj];
}

double Process::C10(int nf, std::vector<double> Convs) {
    double res = 2*B1Coeff[nf-3]*Convs[nFi]*Convs[nFj];
    return res + Convs[nP1Fi]*Convs[nFj] + Convs[nP1Fj]*Convs[nFi];
}

double Process::C23(std::vector<double> Convs) {
    double Fi = Convs[nFi];
    double Fj = Convs[nFj];
    return -(pow(A1Coeff,2)*Fi*Fj);
}

double Process::C22(int nf, std::vector<double> Convs) {
    double CA = 3;
    double beta0 = (11*CA-2*nf)/12.0;
    double Fi = Convs[nFi];
    double Fj = Convs[nFj];
    double P1Fi = Convs[nP1Fi];
    double P1Fj = Convs[nP1Fj];

    return -3*A1Coeff*B1Coeff[nf-3]*Fi*Fj + 2*A1Coeff*beta0*Fi*Fj - (3*A1Coeff*Fj*P1Fi)/2. - (3*A1Coeff*Fi*P1Fj)/2.;
}

double Process::C21(int nf, std::vector<double> Convs) {
    double CA = 3;
    double beta0 = (11*CA-2*nf)/12.0;
    double Fi = Convs[nFi];
    double Fj = Convs[nFj];
    double P1Fi = Convs[nP1Fi];
    double P1Fj = Convs[nP1Fj];
    double C1Fi = Convs[nC1Fi];
    double C1Fj = Convs[nC1Fj];
    double P1P1Fi = Convs[nP1P1Fi];
    double P1P1Fj = Convs[nP1P1Fj];

    return 2*A1Coeff*C1Fj*Fi + 2*A1Coeff*C1Fi*Fj + 2*A2Coeff[nf-3]*Fi*Fj - 2*pow(B1Coeff[nf-3],2)*Fi*Fj + 2*B1Coeff[nf-3]*beta0*Fi*Fj - 2*B1Coeff[nf-3]*Fj*P1Fi + beta0*Fj*P1Fi - 2*B1Coeff[nf-3]*Fi*P1Fj + beta0*Fi*P1Fj - 
   P1Fi*P1Fj - (Fj*P1P1Fi)/2. - (Fi*P1P1Fj)/2.;
}

double Process::C20(int nf, std::vector<double> Convs) {
    double CA = 3;
    double ZETA3 = 1.20205690315959;
    double beta0 = (11*CA-2*nf)/12.0;
    double Fi = Convs[nFi];
    double Fj = Convs[nFj];
    double P1Fi = Convs[nP1Fi];
    double P1Fj = Convs[nP1Fj];
    double P2Fi = Convs[nP2Fi];
    double P2Fj = Convs[nP2Fj];
    double C1Fi = Convs[nC1Fi];
    double C1Fj = Convs[nC1Fj];
    double C1P1Fi = Convs[nC1P1Fi];
    double C1P1Fj = Convs[nC1P1Fj];

    return 2*B1Coeff[nf-3]*C1Fj*Fi - 2*beta0*C1Fj*Fi + C1P1Fj*Fi + 2*B1Coeff[nf-3]*C1Fi*Fj - 2*beta0*C1Fi*Fj + C1P1Fi*Fj + 2*B2Coeff[nf-3]*Fi*Fj + C1Fj*P1Fi + C1Fi*P1Fj + (Fj*P2Fi)/2. + (Fi*P2Fj)/2. + 
   4*pow(A1Coeff,2)*Fi*Fj*ZETA3;
}

double Process::C35(std::vector<double> Convs) {
    double Fi = Convs[nFi];
    double Fj = Convs[nFj];

    return (pow(A1Coeff,3)*Fi*Fj)/4.;
}

double Process::C34(int nf, std::vector<double> Convs) {
    double CA = 3;
    double beta0 = (11*CA-2*nf)/12.0;
    double Fi = Convs[nFi];
    double Fj = Convs[nFj];
    double P1Fi = Convs[nP1Fi];
    double P1Fj = Convs[nP1Fj];

    return (5*pow(A1Coeff,2)*B1Coeff[nf-3]*Fi*Fj)/4. - (5*pow(A1Coeff,2)*beta0*Fi*Fj)/3. + (5*pow(A1Coeff,2)*Fj*P1Fi)/8. + (5*pow(A1Coeff,2)*Fi*P1Fj)/8.;
}

double Process::C33(int nf, std::vector<double> Convs) {
    double CA = 3;
    double beta0 = (11*CA-2*nf)/12.0;
    double Fi = Convs[nFi];
    double Fj = Convs[nFj];
    double P1Fi = Convs[nP1Fi];
    double P1Fj = Convs[nP1Fj];
    double C1Fi = Convs[nC1Fi];
    double C1Fj = Convs[nC1Fj];
    double P1P1Fi = Convs[nP1P1Fi];
    double P1P1Fj = Convs[nP1P1Fj];

    return -(pow(A1Coeff,2)*C1Fj*Fi) - pow(A1Coeff,2)*C1Fi*Fj - 2*A1Coeff*A2Coeff[nf-3]*Fi*Fj + 2*A1Coeff*pow(B1Coeff[nf-3],2)*Fi*Fj - (14*A1Coeff*B1Coeff[nf-3]*beta0*Fi*Fj)/3. + 2*A1Coeff*pow(beta0,2)*Fi*Fj + 
   2*A1Coeff*B1Coeff[nf-3]*Fj*P1Fi - (7*A1Coeff*beta0*Fj*P1Fi)/3. + 2*A1Coeff*B1Coeff[nf-3]*Fi*P1Fj - (7*A1Coeff*beta0*Fi*P1Fj)/3. + A1Coeff*P1Fi*P1Fj + (A1Coeff*Fj*P1P1Fi)/2. + (A1Coeff*Fi*P1P1Fj)/2.;

}

double Process::C32(int nf, std::vector<double> Convs) {
    double CA = 3;
    double CF = 4.0/3.0;
    double ZETA3 = 1.20205690315959;
    double beta0 = (11*CA-2*nf)/12.0;
    double beta1 = (17*CA*CA-5*CA*nf-3*CF*nf)/24.0;
    double Fi = Convs[nFi];
    double Fj = Convs[nFj];
    double P1Fi = Convs[nP1Fi];
    double P1Fj = Convs[nP1Fj];
    double P2Fi = Convs[nP2Fi];
    double P2Fj = Convs[nP2Fj];
    double P1P1Fi = Convs[nP1P1Fi];
    double P1P1Fj = Convs[nP1P1Fj];
    double P1P1P1Fi = Convs[nP1P1P1Fi];
    double P1P1P1Fj = Convs[nP1P1P1Fj];
    double C1Fi = Convs[nC1Fi];
    double C1Fj = Convs[nC1Fj];
    double C1P1Fi = Convs[nC1P1Fi];
    double C1P1Fj = Convs[nC1P1Fj];

    return -3*A1Coeff*B1Coeff[nf-3]*C1Fj*Fi+5*A1Coeff*beta0*C1Fj*Fi-3*A1Coeff*C1P1Fj*Fi/2.-3*A1Coeff*B1Coeff[nf-3]*C1Fi*Fj+5*A1Coeff*beta0*C1Fi*Fj
           -3*A1Coeff*C1P1Fi*Fj/2.-3*A2Coeff[nf-3]*B1Coeff[nf-3]*Fi*Fj+pow(B1Coeff[nf-3],3)*Fi*Fj-3*A1Coeff*B2Coeff[nf-3]*Fi*Fj
           +4*A2Coeff[nf-3]*beta0*Fi*Fj - 3*pow(B1Coeff[nf-3],2)*beta0*Fi*Fj + 2*B1Coeff[nf-3]*pow(beta0,2)*Fi*Fj + 2*A1Coeff*beta1*Fi*Fj - 
   (3*A1Coeff*C1Fj*P1Fi)/2. - (3*A2Coeff[nf-3]*Fj*P1Fi)/2. + (3*pow(B1Coeff[nf-3],2)*Fj*P1Fi)/2. - 3*B1Coeff[nf-3]*beta0*Fj*P1Fi + pow(beta0,2)*Fj*P1Fi - (3*A1Coeff*C1Fi*P1Fj)/2. - (3*A2Coeff[nf-3]*Fi*P1Fj)/2. + 
   (3*pow(B1Coeff[nf-3],2)*Fi*P1Fj)/2. - 3*B1Coeff[nf-3]*beta0*Fi*P1Fj + pow(beta0,2)*Fi*P1Fj + (3*B1Coeff[nf-3]*P1Fi*P1Fj)/2. - (3*beta0*P1Fi*P1Fj)/2. + (3*B1Coeff[nf-3]*Fj*P1P1Fi)/4. - (3*beta0*Fj*P1P1Fi)/4. + 
   (3*P1Fj*P1P1Fi)/8. + (3*B1Coeff[nf-3]*Fi*P1P1Fj)/4. - (3*beta0*Fi*P1P1Fj)/4. + (3*P1Fi*P1P1Fj)/8. + (Fj*P1P1P1Fi)/8. + (Fi*P1P1P1Fj)/8. - (3*A1Coeff*Fj*P2Fi)/4. - (3*A1Coeff*Fi*P2Fj)/4. - 
   10*pow(A1Coeff,3)*Fi*Fj*ZETA3;
}

double Process::C31(int nf, std::vector<double> Convs) {
    double CA = 3;
    double CF = 4.0/3.0;
    double ZETA3 = 1.20205690315959;
    double beta0 = (11*CA-2*nf)/12.0;
    double beta1 = (17*CA*CA-5*CA*nf-3*CF*nf)/24.0;
    double Fi = Convs[nFi];
    double Fj = Convs[nFj];
    double P1Fi = Convs[nP1Fi];
    double P1Fj = Convs[nP1Fj];
    double P2Fi = Convs[nP2Fi];
    double P2Fj = Convs[nP2Fj];
    double P1P1Fi = Convs[nP1P1Fi];
    double P1P1Fj = Convs[nP1P1Fj];
    double P1P2Fi = Convs[nP1P2Fi];
    double P1P2Fj = Convs[nP1P2Fj];
    double P2P1Fi = Convs[nP2P1Fi];
    double P2P1Fj = Convs[nP2P1Fj];
    double P1P1P1Fi = Convs[nP1P1P1Fi];
    double P1P1P1Fj = Convs[nP1P1P1Fj];
    double C1Fi = Convs[nC1Fi];
    double C1Fj = Convs[nC1Fj];
    double C2Fi = Convs[nC2Fi];
    double C2Fj = Convs[nC2Fj];
    double C1P1Fi = Convs[nC1P1Fi];
    double C1P1Fj = Convs[nC1P1Fj];
    double C1P1P1Fi = Convs[nC1P1P1Fi];
    double C1P1P1Fj = Convs[nC1P1P1Fj];

    return 2*A1Coeff*C1Fi*C1Fj + 2*A2Coeff[nf-3]*C1Fj*Fi - 2*pow(B1Coeff[nf-3],2)*C1Fj*Fi + 6*B1Coeff[nf-3]*beta0*C1Fj*Fi - 4*pow(beta0,2)*C1Fj*Fi - 2*B1Coeff[nf-3]*C1P1Fj*Fi + 3*beta0*C1P1Fj*Fi - (C1P1P1Fj*Fi)/2. + 
   2*A1Coeff*C2Fj*Fi + 2*A2Coeff[nf-3]*C1Fi*Fj - 2*pow(B1Coeff[nf-3],2)*C1Fi*Fj + 6*B1Coeff[nf-3]*beta0*C1Fi*Fj - 4*pow(beta0,2)*C1Fi*Fj - 2*B1Coeff[nf-3]*C1P1Fi*Fj + 3*beta0*C1P1Fi*Fj - (C1P1P1Fi*Fj)/2. + 
   2*A1Coeff*C2Fi*Fj + 2*A3Coeff[nf-3]*Fi*Fj - 4*B1Coeff[nf-3]*B2Coeff[nf-3]*Fi*Fj + 4*B2Coeff[nf-3]*beta0*Fi*Fj + 2*B1Coeff[nf-3]*beta1*Fi*Fj - 2*B1Coeff[nf-3]*C1Fj*P1Fi + 3*beta0*C1Fj*P1Fi - C1P1Fj*P1Fi - 2*B2Coeff[nf-3]*Fj*P1Fi + 
   beta1*Fj*P1Fi - 2*B1Coeff[nf-3]*C1Fi*P1Fj + 3*beta0*C1Fi*P1Fj - C1P1Fi*P1Fj - 2*B2Coeff[nf-3]*Fi*P1Fj + beta1*Fi*P1Fj - (C1Fj*P1P1Fi)/2. - (C1Fi*P1P1Fj)/2. - (Fj*P1P2Fi)/4. - (Fi*P1P2Fj)/4. - 
   B1Coeff[nf-3]*Fj*P2Fi + beta0*Fj*P2Fi - (P1Fj*P2Fi)/2. - B1Coeff[nf-3]*Fi*P2Fj + beta0*Fi*P2Fj - (P1Fi*P2Fj)/2. - (Fj*P2P1Fi)/4. - (Fi*P2P1Fj)/4. - 20*pow(A1Coeff,2)*B1Coeff[nf-3]*Fi*Fj*ZETA3 + 
   (80*pow(A1Coeff,2)*beta0*Fi*Fj*ZETA3)/3. - 10*pow(A1Coeff,2)*Fj*P1Fi*ZETA3 - 10*pow(A1Coeff,2)*Fi*P1Fj*ZETA3;
}

double Process::C30(int nf, std::vector<double> Convs) {
    double CA = 3;
    double CF = 4.0/3.0;
    double ZETA3 = 1.20205690315959;
    double ZETA5 = 1.03692775514337;
    double beta0 = (11*CA-2*nf)/12.0;
    double beta1 = (17*CA*CA-5*CA*nf-3*CF*nf)/24.0;
    double Fi = Convs[nFi];
    double Fj = Convs[nFj];
    double P1Fi = Convs[nP1Fi];
    double P1Fj = Convs[nP1Fj];
    double P2Fi = Convs[nP2Fi];
    double P2Fj = Convs[nP2Fj];
    double P3Fi = Convs[nP3Fi];
    double P3Fj = Convs[nP3Fj];
    double P1P1Fi = Convs[nP1P1Fi];
    double P1P1Fj = Convs[nP1P1Fj];
    double P1P2Fi = Convs[nP1P2Fi];
    double P1P2Fj = Convs[nP1P2Fj];
    double P2P1Fi = Convs[nP2P1Fi];
    double P2P1Fj = Convs[nP2P1Fj];
    double P1P1P1Fi = Convs[nP1P1P1Fi];
    double P1P1P1Fj = Convs[nP1P1P1Fj];
    double C1Fi = Convs[nC1Fi];
    double C1Fj = Convs[nC1Fj];
    double C2Fi = Convs[nC2Fi];
    double C2Fj = Convs[nC2Fj];
    double C1P1Fi = Convs[nC1P1Fi];
    double C1P1Fj = Convs[nC1P1Fj];
    double C1P2Fi = Convs[nC1P2Fi];
    double C1P2Fj = Convs[nC1P2Fj];
    double C2P1Fi = Convs[nC2P1Fi];
    double C2P1Fj = Convs[nC2P1Fj];
    double C1P1P1Fi = Convs[nC1P1P1Fi];
    double C1P1P1Fj = Convs[nC1P1P1Fj];

    return 2*B1Coeff[nf-3]*C1Fi*C1Fj - 4*beta0*C1Fi*C1Fj + C1Fj*C1P1Fi + C1Fi*C1P1Fj + 2*B2Coeff[nf-3]*C1Fj*Fi - 2*beta1*C1Fj*Fi + (C1P2Fj*Fi)/2. + 2*B1Coeff[nf-3]*C2Fj*Fi - 4*beta0*C2Fj*Fi + C2P1Fj*Fi + 
   2*B2Coeff[nf-3]*C1Fi*Fj - 2*beta1*C1Fi*Fj + (C1P2Fi*Fj)/2. + 2*B1Coeff[nf-3]*C2Fi*Fj - 4*beta0*C2Fi*Fj + C2P1Fi*Fj + 2*B3Coeff[nf-3]*Fi*Fj + C2Fj*P1Fi + C2Fi*P1Fj + (C1Fj*P2Fi)/2. + (C1Fi*P2Fj)/2. + 
   (Fj*P3Fi)/4. + (Fi*P3Fj)/4. + 4*pow(A1Coeff,2)*C1Fj*Fi*ZETA3 + 4*pow(A1Coeff,2)*C1Fi*Fj*ZETA3 + 8*A1Coeff*A2Coeff[nf-3]*Fi*Fj*ZETA3 - 8*A1Coeff*pow(B1Coeff[nf-3],2)*Fi*Fj*ZETA3 + 
   (56*A1Coeff*B1Coeff[nf-3]*beta0*Fi*Fj*ZETA3)/3. - 8*A1Coeff*pow(beta0,2)*Fi*Fj*ZETA3 - 8*A1Coeff*B1Coeff[nf-3]*Fj*P1Fi*ZETA3 + (28*A1Coeff*beta0*Fj*P1Fi*ZETA3)/3. - 8*A1Coeff*B1Coeff[nf-3]*Fi*P1Fj*ZETA3 + 
   (28*A1Coeff*beta0*Fi*P1Fj*ZETA3)/3. - 4*A1Coeff*P1Fi*P1Fj*ZETA3 - 2*A1Coeff*Fj*P1P1Fi*ZETA3 - 2*A1Coeff*Fi*P1P1Fj*ZETA3 - 12*pow(A1Coeff,3)*Fi*Fj*ZETA5;
}

double Process::C21Log(int i, int j, int nf, double x1, double x2, double Q, double muR, double muF) {
    double CA = 3;
    double beta0 = (11*CA-2*nf)/12.0;
    double Fi = pdf -> Apdf(i,x1,muF,set);
    double Fj = pdf -> Apdf(j,x2,muF,set);
    double P1Fi = P1ConvF(i,x1,muF,hoppet);
    double P1Fj = P1ConvF(j,x2,muF,hoppet);
    double lnMuR = 2*log(Q/muR);
    double lnMuF = 2*log(Q/muF);

    return -2*A1Coeff*beta0*Fi*Fj*lnMuR + lnMuF*(A1Coeff*Fj*P1Fi + A1Coeff*Fi*P1Fj);
}

double Process::C20Log(int i, int j, int nf, double x1, double x2, double Q, double muR, double muF) {
    double CA = 3;
    double ZETA3 = 1.20205690315959;
    double beta0 = (11*CA-2*nf)/12.0;
    double Fi = pdf -> Apdf(i,x1,Q,set);
    double Fj = pdf -> Apdf(j,x2,Q,set);
    double P1Fi = P1ConvF(i,x1,Q,hoppet);
    double P1Fj = P1ConvF(j,x2,Q,hoppet);
    double P1P1Fi = P1P1ConvF(i,x1,Q,hoppet);
    double P1P1Fj = P1P1ConvF(j,x2,Q,hoppet);
    double lnMuR = 2*log(Q/muR);
    double lnMuF = 2*log(Q/muF);

    return lnMuR*(-2*B1Coeff[nf-3]*beta0*Fi*Fj - beta0*Fj*P1Fi - beta0*Fi*P1Fj) + lnMuF*(B1Coeff[nf-3]*Fj*P1Fi + B1Coeff[nf-3]*Fi*P1Fj + P1Fi*P1Fj + (Fj*P1P1Fi)/2. + (Fi*P1P1Fj)/2.);
}

double Process::C33Log(int i, int j, int nf, double x1, double x2, double Q, double muR, double muF) {
    double CA = 3;
    double beta0 = (11*CA-2*nf)/12.0;
    double Fi = pdf -> Apdf(i,x1,Q,set);
    double Fj = pdf -> Apdf(j,x2,Q,set);
    double P1Fi = P1ConvF(i,x1,Q,hoppet);
    double P1Fj = P1ConvF(j,x2,Q,hoppet);
    double lnMuR = 2*log(Q/muR);
    double lnMuF = 2*log(Q/muF);

    return 2*pow(A1Coeff,2)*beta0*Fi*Fj*lnMuR + lnMuF*(-(pow(A1Coeff,2)*Fj*P1Fi)/2. - (pow(A1Coeff,2)*Fi*P1Fj)/2.);

}

double Process::C32Log(int i, int j, int nf, double x1, double x2, double Q, double muR, double muF) {
    double CA = 3;
    double CF = 4.0/3.0;
    double ZETA3 = 1.20205690315959;
    double beta0 = (11*CA-2*nf)/12.0;
    double beta1 = (17*CA*CA-5*CA*nf-3*CF*nf)/24.0;
    double Fi = pdf -> Apdf(i,x1,Q,set);
    double Fj = pdf -> Apdf(j,x2,Q,set);
    double P1Fi = P1ConvF(i,x1,Q,hoppet);
    double P1Fj = P1ConvF(j,x2,Q,hoppet);
    double P1P1Fi = P1P1ConvF(i,x1,Q,hoppet);
    double P1P1Fj = P1P1ConvF(j,x2,Q,hoppet);
    double lnMuR = 2*log(Q/muR);
    double lnMuF = 2*log(Q/muF);

    return lnMuR*(6*A1Coeff*B1Coeff[nf-3]*beta0*Fi*Fj - 4*A1Coeff*pow(beta0,2)*Fi*Fj + 3*A1Coeff*beta0*Fj*P1Fi + 3*A1Coeff*beta0*Fi*P1Fj) + 
   lnMuF*((-3*A1Coeff*B1Coeff[nf-3]*Fj*P1Fi)/2. + A1Coeff*beta0*Fj*P1Fi - (3*A1Coeff*B1Coeff[nf-3]*Fi*P1Fj)/2. + A1Coeff*beta0*Fi*P1Fj - (3*A1Coeff*P1Fi*P1Fj)/2. - (3*A1Coeff*Fj*P1P1Fi)/4. - 
      (3*A1Coeff*Fi*P1P1Fj)/4.);
}

double Process::C31Log(int i, int j, int nf, double x1, double x2, double Q, double muR, double muF) {
    double CA = 3;
    double CF = 4.0/3.0;
    double ZETA3 = 1.20205690315959;
    double beta0 = (11*CA-2*nf)/12.0;
    double beta1 = (17*CA*CA-5*CA*nf-3*CF*nf)/24.0;
    double Fi = pdf -> Apdf(i,x1,Q,set);
    double Fj = pdf -> Apdf(j,x2,Q,set);
    double P1Fi = P1ConvF(i,x1,Q,hoppet);
    double P1Fj = P1ConvF(j,x2,Q,hoppet);
    double P2Fi = P2ConvF(i,x1,Q,hoppet);
    double P2Fj = P2ConvF(j,x2,Q,hoppet);
    double P1P1Fi = P1P1ConvF(i,x1,Q,hoppet);
    double P1P1Fj = P1P1ConvF(j,x2,Q,hoppet);
    double P1P1P1Fi = P1P1P1ConvF(i,x1,Q,hoppet);
    double P1P1P1Fj = P1P1P1ConvF(j,x2,Q,hoppet);
    double C1Fi = C1ConvF(i,x1,Q);
    double C1Fj = C1ConvF(j,x2,Q);
    double C1P1Fi = C1P1ConvF(i,x1,Q,hoppet);
    double C1P1Fj = C1P1ConvF(j,x2,Q,hoppet);
    double lnMuR = 2*log(Q/muR);
    double lnMuF = 2*log(Q/muF);

    return 2*A1Coeff*pow(beta0,2)*Fi*Fj*pow(lnMuR,2) + pow(lnMuF,2)*((A1Coeff*beta0*Fj*P1Fi)/2. + (A1Coeff*beta0*Fi*P1Fj)/2. + (A1Coeff*P1Fi*P1Fj)/2. + (A1Coeff*Fj*P1P1Fi)/4. + 
      (A1Coeff*Fi*P1P1Fj)/4.) + lnMuR*(-4*A1Coeff*beta0*C1Fj*Fi - 4*A1Coeff*beta0*C1Fi*Fj - 4*A2Coeff[nf-3]*beta0*Fi*Fj + 4*pow(B1Coeff[nf-3],2)*beta0*Fi*Fj - 4*B1Coeff[nf-3]*pow(beta0,2)*Fi*Fj - 
      2*A1Coeff*beta1*Fi*Fj + 4*B1Coeff[nf-3]*beta0*Fj*P1Fi - 2*pow(beta0,2)*Fj*P1Fi + 4*B1Coeff[nf-3]*beta0*Fi*P1Fj - 2*pow(beta0,2)*Fi*P1Fj + 2*beta0*P1Fi*P1Fj + 
      lnMuF*(-2*A1Coeff*beta0*Fj*P1Fi - 2*A1Coeff*beta0*Fi*P1Fj) + beta0*Fj*P1P1Fi + beta0*Fi*P1P1Fj) + 
   lnMuF*(A1Coeff*C1P1Fj*Fi + A1Coeff*C1P1Fi*Fj + A1Coeff*C1Fj*P1Fi + A2Coeff[nf-3]*Fj*P1Fi - pow(B1Coeff[nf-3],2)*Fj*P1Fi + B1Coeff[nf-3]*beta0*Fj*P1Fi + A1Coeff*C1Fi*P1Fj + A2Coeff[nf-3]*Fi*P1Fj - 
      pow(B1Coeff[nf-3],2)*Fi*P1Fj + B1Coeff[nf-3]*beta0*Fi*P1Fj - 2*B1Coeff[nf-3]*P1Fi*P1Fj + beta0*P1Fi*P1Fj - B1Coeff[nf-3]*Fj*P1P1Fi + (beta0*Fj*P1P1Fi)/2. - (3*P1Fj*P1P1Fi)/4. - B1Coeff[nf-3]*Fi*P1P1Fj + 
      (beta0*Fi*P1P1Fj)/2. - (3*P1Fi*P1P1Fj)/4. - (Fj*P1P1P1Fi)/4. - (Fi*P1P1P1Fj)/4. + (A1Coeff*Fj*P2Fi)/2. + (A1Coeff*Fi*P2Fj)/2.);
}

double Process::C30Log(int i, int j, int nf, double x1, double x2, double Q, double muR, double muF) {
    double CA = 3;
    double CF = 4.0/3.0;
    double ZETA3 = 1.20205690315959;
    double ZETA5 = 1.03692775514337;
    double beta0 = (11*CA-2*nf)/12.0;
    double beta1 = (17*CA*CA-5*CA*nf-3*CF*nf)/24.0;
    double Fi = pdf -> Apdf(i,x1,Q,set);
    double Fj = pdf -> Apdf(j,x2,Q,set);
    double P1Fi = P1ConvF(i,x1,Q,hoppet);
    double P1Fj = P1ConvF(j,x2,Q,hoppet);
    double P2Fi = P2ConvF(i,x1,Q,hoppet);
    double P2Fj = P2ConvF(j,x2,Q,hoppet);
    double P1P1Fi = P1P1ConvF(i,x1,Q,hoppet);
    double P1P1Fj = P1P1ConvF(j,x2,Q,hoppet);
    double P1P2Fi = P1P2ConvF(i,x1,Q,hoppet);
    double P1P2Fj = P1P2ConvF(j,x2,Q,hoppet);
    double P2P1Fi = P2P1ConvF(i,x1,Q,hoppet);
    double P2P1Fj = P2P1ConvF(j,x2,Q,hoppet);
    double P1P1P1Fi = P1P1P1ConvF(i,x1,Q,hoppet);
    double P1P1P1Fj = P1P1P1ConvF(j,x2,Q,hoppet);
    double C1Fi = C1ConvF(i,x1,Q);
    double C1Fj = C1ConvF(j,x2,Q);
    double C1P1Fi = C1P1ConvF(i,x1,Q,hoppet);
    double C1P1Fj = C1P1ConvF(j,x2,Q,hoppet);
    double C1P1P1Fi = C1P1P1ConvF(i,x1,Q,hoppet);
    double C1P1P1Fj = C1P1P1ConvF(j,x2,Q,hoppet);
    double lnMuR = 2*log(Q/muR);
    double lnMuF = 2*log(Q/muF);

    return pow(lnMuR,2)*(2*B1Coeff[nf-3]*pow(beta0,2)*Fi*Fj + pow(beta0,2)*Fj*P1Fi + pow(beta0,2)*Fi*P1Fj) + 
   pow(lnMuF,2)*((B1Coeff[nf-3]*beta0*Fj*P1Fi)/2. + (B1Coeff[nf-3]*beta0*Fi*P1Fj)/2. + (B1Coeff[nf-3]*P1Fi*P1Fj)/2. + (beta0*P1Fi*P1Fj)/2. + (B1Coeff[nf-3]*Fj*P1P1Fi)/4. + (beta0*Fj*P1P1Fi)/4. + (3*P1Fj*P1P1Fi)/8. + 
      (B1Coeff[nf-3]*Fi*P1P1Fj)/4. + (beta0*Fi*P1P1Fj)/4. + (3*P1Fi*P1P1Fj)/8. + (Fj*P1P1P1Fi)/8. + (Fi*P1P1P1Fj)/8.) + 
   lnMuR*(-4*B1Coeff[nf-3]*beta0*C1Fj*Fi + 4*pow(beta0,2)*C1Fj*Fi - 2*beta0*C1P1Fj*Fi - 4*B1Coeff[nf-3]*beta0*C1Fi*Fj + 4*pow(beta0,2)*C1Fi*Fj - 2*beta0*C1P1Fi*Fj - 4*B2Coeff[nf-3]*beta0*Fi*Fj - 
      2*B1Coeff[nf-3]*beta1*Fi*Fj - 2*beta0*C1Fj*P1Fi - beta1*Fj*P1Fi - 2*beta0*C1Fi*P1Fj - beta1*Fi*P1Fj + 
      lnMuF*(-2*B1Coeff[nf-3]*beta0*Fj*P1Fi - 2*B1Coeff[nf-3]*beta0*Fi*P1Fj - 2*beta0*P1Fi*P1Fj - beta0*Fj*P1P1Fi - beta0*Fi*P1P1Fj) - beta0*Fj*P2Fi - beta0*Fi*P2Fj - 8*pow(A1Coeff,2)*beta0*Fi*Fj*ZETA3)
    + lnMuF*(B1Coeff[nf-3]*C1P1Fj*Fi - beta0*C1P1Fj*Fi + (C1P1P1Fj*Fi)/2. + B1Coeff[nf-3]*C1P1Fi*Fj - beta0*C1P1Fi*Fj + (C1P1P1Fi*Fj)/2. + B1Coeff[nf-3]*C1Fj*P1Fi - beta0*C1Fj*P1Fi + C1P1Fj*P1Fi + 
      B2Coeff[nf-3]*Fj*P1Fi + B1Coeff[nf-3]*C1Fi*P1Fj - beta0*C1Fi*P1Fj + C1P1Fi*P1Fj + B2Coeff[nf-3]*Fi*P1Fj + (C1Fj*P1P1Fi)/2. + (C1Fi*P1P1Fj)/2. + (Fj*P1P2Fi)/4. + (Fi*P1P2Fj)/4. + (B1Coeff[nf-3]*Fj*P2Fi)/2. + 
      (P1Fj*P2Fi)/2. + (B1Coeff[nf-3]*Fi*P2Fj)/2. + (P1Fi*P2Fj)/2. + (Fj*P2P1Fi)/4. + (Fi*P2P1Fj)/4. + 2*pow(A1Coeff,2)*Fj*P1Fi*ZETA3 + 2*pow(A1Coeff,2)*Fi*P1Fj*ZETA3);
}







