#include "Process.hh"
#include "Utility.hh"

// Driver code for preforming the asymptotic calculation piece
std::vector<double> Process::Asym(std::vector<double> Point) {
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

    asym = GetAsym(x1,x2,amu,Qt);
    SetCoupling(Q);
    for(int i = 0; i < nModesAsym; i++) asym[i] *= hbarc2*pdf->Alpi(amu)/Qt/ECM/ECM*coupl;
    if(nModesAsym > 1 && std::abs(asym[1]/asym[0]) < 1E-16) asym[1] = 0; // Set asym[1] to 0 if numerical calculation results in a very small non-zero result
    return asym;
}

double Process::testAsym() {
    double x = 0.011398524999;
    double xTest = 1.125E-2;
    double amu=90;
    std::cout << pdf -> Apdf(2,xTest,amu) << " " << P2ConvF(2,xTest,amu) << " " << P1P1ConvF(2,xTest,amu) << " " << C1P1ConvF(2,xTest,amu) << " " << C1ConvF(2,xTest,amu) << " " << P1ConvF(2,xTest,amu) << std::endl;
    double dlnQ = 2*log(91.18/0.1);
    std::cout << P2ConvF(1, 0.011398524999, 91.19) << std::endl;
    std::cout << P2ConvF(2, 0.011398524999, 91.19) << std::endl;
    std::cout << P2ConvF(3, 0.011398524999, 91.19) << std::endl;
    std::cout << P2ConvF(4, 0.011398524999, 91.19) << std::endl;
    std::cout << P2ConvF(5, 0.011398524999, 91.19) << std::endl;
    std::cout << "1C1: " << C11(2,-2,5,xTest,xTest,91.18,91.18,91.18) << std::endl;
    std::cout << "1C0: " << C10(2,-2,5,xTest,xTest,91.18,91.18,91.18) << std::endl;
    std::cout << "2C3: " << C23(2,-2,5,xTest,xTest,91.18,91.18,91.18) << std::endl;
    std::cout << "2C2: " << C22(2,-2,5,xTest,xTest,91.18,91.18,91.18) << std::endl;
    std::cout << "2C1: " << C21(2,-2,5,xTest,xTest,91.18,91.18,91.18) << std::endl;
    std::cout << "2C0: " << C20(2,-2,5,xTest,xTest,91.18,91.18,91.18) << std::endl;
    std::cout << "3C5: " << C35(2,-2,5,x,x,91.18,91.18,91.18) << std::endl;
    std::cout << "3C4: " << C34(2,-2,5,x,x,91.18,91.18,91.18) << std::endl;
    std::cout << "3C3: " << C33(2,-2,5,x,x,91.18,91.18,91.18) << std::endl;
    std::cout << "3C2: " << C32(2,-2,5,x,x,91.18,91.18,91.18) << std::endl;
    std::cout << "3C1: " << C31(2,-2,5,x,x,91.18,91.18,91.18) << std::endl;
    std::cout << "3C0: " << C30(2,-2,5,x,x,91.18,91.18,91.18) << std::endl;
    std::cout << "a_s tot: " << (C11(2,-2,5,x,x,91.18,91.18,91.18)*dlnQ+C10(2,-2,5,x,x,91.18,91.18,91.18))*pdf->Alpi(91.18) << std::endl;
    std::cout << "a_s^2 tot: " << (C23(2,-2,5,x,x,91.18,91.18,91.18)*pow(dlnQ,3)
                                  +C22(2,-2,5,x,x,91.18,91.18,91.18)*pow(dlnQ,2)
                                  +C21(2,-2,5,x,x,91.18,91.18,91.18)*dlnQ
                                  +C20(2,-2,5,x,x,91.18,91.18,91.18))*pow(pdf->Alpi(91.18),2) << std::endl;
    std::cout << "a_s^3 tot: " << (C35(2,-2,5,x,x,91.18,91.18,91.18)*pow(dlnQ,5)
                                  +C34(2,-2,5,x,x,91.18,91.18,91.18)*pow(dlnQ,4)
                                  +C33(2,-2,5,x,x,91.18,91.18,91.18)*pow(dlnQ,3)
                                  +C32(2,-2,5,x,x,91.18,91.18,91.18)*pow(dlnQ,2)
                                  +C31(2,-2,5,x,x,91.18,91.18,91.18)*dlnQ
                                  +C30(2,-2,5,x,x,91.18,91.18,91.18))*pow(pdf->Alpi(91.18),3)/8.0 << std::endl;
    std::vector<double> Point {90.00, 1.004, 0};
    std::vector<double> qtList = {0.09106,0.1006,0.1112,0.1229,0.1358,0.1501,0.1659,0.1834,0.2027,0.224,0.2475,0.2736,0.3023,0.3341,0.3693,0.4081,0.451,0.4985,0.5509,0.6088,0.6729,0.7436,0.8218,0.9083,1.004,1.109,1.226,1.355,1.497,1.655,1.829,2.021,2.234,2.469,2.729,3.016,3.333,3.683,4.071,4.499,4.972,5.495,6.073,6.711,7.417,8.197,9.059,10.01,11.06,12.23,13.51,14.94,16.51,18.24,19.56,20.16,21.73,22.28,23.87,24.63,25.49,26.34,26.8,27.22,28.0,28.45,29.0,29.56,29.75,30.08,30.75,31.48,32.0,32.46,32.75,33.24,34,34.5,35,36.74,37.25,38,39,40.6,41,42,43,44.87,45,46,47,48,49.59,50,51,52,53,54.81,56,58,60.57,66.94,73.98,81.76,90.36,99.86,110.4,120,130,140,150,160,170,180,190,200,210,220,230,240,250,260,270,280,290,300};
    std::cout << std::setprecision(6) << std::fixed;
    for(int i = 0; i < qtList.size(); i++) {
        Point[1] = qtList[i];
        AOrder = 1;
        std::vector<double> LO = Asym(Point);
        AOrder = 2;
        std::vector<double> NLO = Asym(Point);
        std::cout << Point[1] << "\t" << LO[0] << "\t" << NLO[0] << "\t" << NLO[0]/LO[0] << std::endl;
    }
}

double Process::C11(int i, int j, int nf, double x1, double x2, double muR, double Q, double muF) {
    return 2*A1Coeff*pdf->Apdf(i,x1,muF)*pdf->Apdf(j,x2,muF);
}

double Process::C10(int i, int j, int nf, double x1, double x2, double muR, double Q, double muF) {
    double res = 2*B1Coeff[nf-3]*pdf->Apdf(i,x1,muF)*pdf->Apdf(j,x2,muF);
    return res + P1ConvF(i,x1,muF)*pdf->Apdf(j,x2,muF) + pdf->Apdf(i,x1,muF)*P1ConvF(j,x2,muF);
}

double Process::C23(int i, int j, int nf, double x1, double x2, double muR, double Q, double muF) {
    return -A1Coeff*A1Coeff*pdf->Apdf(i,x1,muF)*pdf->Apdf(j,x2,muF);
}

double Process::C22(int i, int j, int nf, double x1, double x2, double muR, double Q, double muF) {
    double CA = 3;
    double beta0 = (11*CA-2*nf)/6.0;

    double res = (-3*A1Coeff*B1Coeff[nf-3]+A1Coeff*beta0)*pdf->Apdf(i,x1,muF)*pdf->Apdf(j,x2,muF);

    return res - 1.5*A1Coeff*(P1ConvF(i,x1,muF)*pdf->Apdf(j,x2,muF) + pdf->Apdf(i,x1,muF)*P1ConvF(j,x2,muF));
}

double Process::C21(int i, int j, int nf, double x1, double x2, double muR, double Q, double muF) {
    double CA = 3;
    double beta0 = (11*CA-2*nf)/6.0;
    double P1Fi = P1ConvF(i,x1,muF);
    double P1Fj = P1ConvF(j,x2,muF);
    double Fi = pdf -> Apdf(i,x1,muF);
    double Fj = pdf -> Apdf(j,x2,muF);

    double res = (-2*B1Coeff[nf-3]*B1Coeff[nf-3]+2*A2Coeff[nf-3]+beta0*A1Coeff*2*log(muR/Q)+beta0*B1Coeff[nf-3])*Fi*Fj;
    res += A1Coeff*(2*C1ConvF(i,x1,muF)*Fj-2*P1Fi*Fj*log(muF/Q)+2*C1ConvF(j,x2,muF)*Fi-2*P1Fj*Fi*log(muF/Q));
    res += -2*B1Coeff[nf-3]*P1Fi*Fj-P1Fi*P1Fj/2.0-0.5*(P1P1ConvF(i,x1,muF)-beta0*P1Fi)*Fj;
    res += -2*B1Coeff[nf-3]*P1Fj*Fi-P1Fi*P1Fj/2.0-0.5*(P1P1ConvF(j,x2,muF)-beta0*P1Fj)*Fi;

    return res;
}

double Process::C20(int i, int j, int nf, double x1, double x2, double muR, double Q, double muF) {
    double CA = 3;
    double ZETA3 = 1.20205690315959;
    double beta0 = (11*CA-2*nf)/6.0;
    double P1Fi = P1ConvF(i,x1,muF);
    double P1Fj = P1ConvF(j,x2,muF);
    double C1Fi = C1ConvF(i,x1,muF);
    double C1Fj = C1ConvF(j,x2,muF);
    double lnMuF = 2*log(muF/Q);
    double lnMuR = 2*log(muR/Q);
    double Fi = pdf -> Apdf(i,x1,muF);
    double Fj = pdf -> Apdf(j,x2,muF);

    double res = 2*(2*ZETA3*A1Coeff*A1Coeff+B2Coeff[nf-3]+0.5*beta0*B1Coeff[nf-3]*lnMuR)*Fi*Fj;
    res += C1Fi*P1Fj+C1Fj*P1Fi+B1Coeff[nf-3]*((2*C1Fi-P1Fi*lnMuF)*Fj+(2*C1Fj-P1Fj*lnMuF)*Fi);
    res += -P1Fi*P1Fj*lnMuF + 0.5*beta0*P1Fi*lnMuR*Fj + 0.5*beta0*P1Fj*lnMuR*Fi;
    res += -beta0*C1Fj*Fi-beta0*C1Fi*Fj+C1P1ConvF(i,x1,muF)*Fj-0.5*P1P1ConvF(i,x1,muF)*Fj*lnMuF+C1P1ConvF(j,x2,muF)*Fi-0.5*P1P1ConvF(j,x2,muF)*Fi*lnMuF;
    res += 0.5*(P2ConvF(i,x1,muF)*Fj + P2ConvF(j,x2,muF)*Fi);

    return res;
}

double Process::C35(int i, int j, int nf, double x1, double x2, double muR, double Q, double muF) {
    if(std::abs(i)!=std::abs(j)) return 0;
    return 1.0/8.0*pow(A1Coeff,3)*pdf->Apdf(i,x1,muF)*pdf->Apdf(j,x2,muF);
}

double Process::C34(int i, int j, int nf, double x1, double x2, double muR, double Q, double muF) {
    double CA = 3;
    double beta0 = (11*CA-2*nf)/6.0;

    double res = 0;
    if(std::abs(i)==std::abs(j)) res = (1.0/8.0*B1Coeff[nf-3]-1.0/6.0*beta0)*pdf->Apdf(i,x1,muF)*pdf->Apdf(j,x2,muF);
    return 5*pow(A1Coeff,2)*(res+1.0/8.0*(P1ConvF(i,x1,muF)*pdf->Apdf(j,x2,muF)+P1ConvF(j,x2,muF)*pdf->Apdf(i,x1,muF)));
}

double Process::C33(int i, int j, int nf, double x1, double x2, double muR, double Q, double muF) {
    double CA = 3, CF = 4.0/3.0;
    double beta0 = (11*CA-2*nf)/6.0;
    double beta1 = (17*CA*CA-5*CA*nf-3*CF*nf)/6.0;
    double P1Fi = P1ConvF(i,x1,muF);
    double P1Fj = P1ConvF(j,x2,muF);
    double P1P1Fi = P1P1ConvF(i,x1,muF);
    double P1P1Fj = P1P1ConvF(j,x2,muF);
    double C1Fi = C1ConvF(i,x1,muF);
    double C1Fj = C1ConvF(j,x2,muF);
    double lnMuF = 2*log(muF/Q);
    double lnMuR = 2*log(muR/Q);
    double Fi = pdf -> Apdf(i,x1,muF);
    double Fj = pdf -> Apdf(j,x2,muF);

    double res = A1Coeff*((0.5*A1Coeff*lnMuF+2*B1Coeff[nf-3]-7.0/3.0*beta0)*(P1Fi*Fj+Fi*P1Fj)+(P1P1Fi*Fj+2*P1Fi*P1Fj+Fi*P1P1Fj));
    res += 0.5*A1Coeff*A1Coeff*(C1Fi*Fj+Fi*C1Fj);
    if(std::abs(i)==std::abs(j)) res += A1Coeff*(A1Coeff*-beta0*lnMuR+(-A2Coeff[nf-3]+B1Coeff[nf-3]*B1Coeff[nf-3]-7.0/3.0*B1Coeff[nf-3]*beta0-beta1))*Fi*Fj;

    return res;
}

double Process::C32(int i, int j, int nf, double x1, double x2, double muR, double Q, double muF) {
    double CA = 3, CF = 4.0/3.0;
    double ZETA3 = 1.20205690315959;
    double beta0 = (11*CA-2*nf)/6.0;
    double beta1 = (17*CA*CA-5*CA*nf-3*CF*nf)/6.0;
    double P1Fi = P1ConvF(i,x1,muF);
    double P1Fj = P1ConvF(j,x2,muF);
    double P2Fi = P2ConvF(i,x1,muF);
    double P2Fj = P2ConvF(j,x2,muF);
    double P1P1Fi = P1P1ConvF(i,x1,muF);
    double P1P1Fj = P1P1ConvF(j,x2,muF);
    double P1P1P1Fi = P1P1P1ConvF(i,x1,muF);
    double P1P1P1Fj = P1P1P1ConvF(j,x2,muF);
    double C1Fi = C1ConvF(i,x1,muF);
    double C1Fj = C1ConvF(j,x2,muF);
    double C1P1Fi = C1P1ConvF(i,x1,muF);
    double C1P1Fj = C1P1ConvF(j,x2,muF);
    double lnMuF = 2*log(muF/Q);
    double lnMuR = 2*log(muR/Q);
    double Fi = pdf -> Apdf(i,x1,muF);
    double Fj = pdf -> Apdf(j,x2,muF);

    double resA13 = -5*pow(A1Coeff,3)*ZETA3*Fi*Fj;

    double resA1B1 = -3.0/2.0*(C1Fi*Fj+C1Fj*Fi-(P1Fi*Fj+P1Fj*Fi)*lnMuF);
    if(std::abs(i)==std::abs(j)) resA1B1 += -3*beta0*Fi*Fj*lnMuR;
    double resA1B2 = -3.0/2.0*Fi*Fj;
    double resA1Beta0 = 5.0/2.0*(C1Fi*Fj+C1Fj*Fi)-((P1Fi*Fj+P1Fj*Fi)*(lnMuF+3*lnMuR));
    double resA1Beta1 = -2.0*Fi*Fj*lnMuR;
    double resA1Other = -3.0/2.0*(C1P1Fi*Fj+C1Fi*P1Fj+C1Fj*P1Fi+C1P1Fj*Fi-(P1P1Fi*Fj+2*P1Fi*P1Fj+P1P1Fj*Fi)*lnMuF)-3.0/2.0*(P2Fi*Fj+P2Fj*Fi);
    double resA1 = B1Coeff[nf-3]*resA1B1+beta0*resA1Beta0+resA1Other; 
    if(std::abs(i)==std::abs(j)) resA1 += B2Coeff[nf-3]*resA1B2+beta1*resA1Beta1;

    double resA2 = -3.0/2.0*(P1Fi*Fj+P1Fj*Fi);
    if(std::abs(i)==std::abs(j)) resA2 += (-3.0/2.0*B1Coeff[nf-3]+2*beta0)*Fi*Fj;


    double resB13 = 0.5*Fi*Fj;
    double resB12 = 3.0/2.0*(P1Fi*Fj+P1Fj*Fi);
    double resB12Dij = -3.0/2.0*beta0*Fi*Fj;

    double resB1 = -3*beta0*(P1Fi*Fj+P1Fj*Fi)+3.0/2.0*(P1P1Fi*Fj+P1P1Fj*Fi+2*P1Fi*P1Fj);
    double resB1Dij = -beta1*Fi*Fj;

    double resBeta0 = 3.0/2.0*(P1P1Fi*Fj+P1P1Fj*Fi+2*P1Fi*P1Fj);
    double resBeta1 = -(P1Fi*Fj+P1Fj*Fi);

    double resP13 = P1P1P1Fi*Fj+P1P1Fi*P1Fj+P1Fi*P1P1Fj+Fi*P1P1P1Fj;

    double res = resA13*pow(A1Coeff,3)+resA1*A1Coeff+resA2*A2Coeff[nf-3]+resB12*pow(B1Coeff[nf-3],2)+resB1*B1Coeff[nf-3]+resBeta0*beta0
        +resBeta1*beta1*resP13;

    if(std::abs(i)==std::abs(j)) res += resB13*pow(B1Coeff[nf-3],3) + resB12Dij*pow(B1Coeff[nf-3],2)+resB1Dij*B1Coeff[nf-3];

    return res;

}

double Process::C31(int i, int j, int nf, double x1, double x2, double muR, double Q, double muF) {
    double CA = 3, CF = 4.0/3.0;
    double ZETA3 = 1.20205690315959;
    double beta0 = (11*CA-2*nf)/6.0;
    double beta1 = (17*CA*CA-5*CA*nf-3*CF*nf)/6.0;
    double P1Fi = P1ConvF(i,x1,muF);
    double P1Fj = P1ConvF(j,x2,muF);
    double P2Fi = P2ConvF(i,x1,muF);
    double P2Fj = P2ConvF(j,x2,muF);
    double P1P1Fi = P1P1ConvF(i,x1,muF);
    double P1P1Fj = P1P1ConvF(j,x2,muF);
    double P1P2Fi = P1P2ConvF(i,x1,muF);
    double P1P2Fj = P1P2ConvF(j,x2,muF);
    double P2P1Fi = P2P1ConvF(i,x1,muF);
    double P2P1Fj = P2P1ConvF(j,x2,muF);
    double P1P1P1Fi = P1P1P1ConvF(i,x1,muF);
    double P1P1P1Fj = P1P1P1ConvF(j,x2,muF);
    double C1Fi = C1ConvF(i,x1,muF);
    double C1Fj = C1ConvF(j,x2,muF);
    double C2Fi = C2ConvF(i,x1,muF);
    double C2Fj = C2ConvF(j,x2,muF);
    double C1P1Fi = C1P1ConvF(i,x1,muF);
    double C1P1Fj = C1P1ConvF(j,x2,muF);
    double C1P1P1Fi = C1P1P1ConvF(i,x1,muF);
    double C1P1P1Fj = C1P1P1ConvF(j,x2,muF);
    double lnMuF = 2*log(muF/Q);
    double lnMuR = 2*log(muR/Q);
    double Fi = pdf -> Apdf(i,x1,muF);
    double Fj = pdf -> Apdf(j,x2,muF);

    double P1Square = P1P1Fi*Fj+P1P1Fj*Fi+2*P1Fi*P1Fj;

    double resA12 = (-10*B1Coeff[nf-3]*ZETA3+40.0/3.0*beta0*ZETA3)*Fi*Fj-10*ZETA3*(P1Fi*Fj+Fi*P1Fj);
    double resA1Beta0 = lnMuR*(2*((C1Fi-P1Fi*lnMuF)*Fj+(C1Fj-P1Fj*lnMuF)*Fi)+0.5*(P1Fi*Fj+P1Fj*Fi)*lnMuF*lnMuF);
    double resA1Beta1 = lnMuR*lnMuR*Fi*Fj;
    double resA1Other = C1Fi*C1Fj+lnMuF*(-(C1Fi*P1Fj+C1Fj*P1Fi+C1P1Fi*Fj+Fi*C1P1Fj)-P2Fi*Fj-P2Fj*Fi)+C2Fi*Fj+C2Fj*Fi+0.5*P1Square*lnMuF*lnMuF;
    double resA1 = A1Coeff*(resA1Beta0+resA1Beta1+resA1Other);
    double resA2 = 2*beta0*Fi*Fj*lnMuR+C1Fi*Fj+C1Fj*Fi-(P1Fi*Fj+P1Fj*Fi)*lnMuF;
    double resA3 = Fi*Fj;

    double resB12 = -2*beta0*Fi*Fj*lnMuR-(C1Fi*Fj+C1Fj*Fi)+(P1Fi*Fj+P1Fj*Fi)*lnMuF;
    double resB1 = -2*B2Coeff[nf-3]*Fi*Fj+beta0*(3*(C1Fi*Fj+C1Fj*Fi)-(P1Fi*Fj+P1Fj*Fi)*(lnMuF+4*lnMuR))-2*beta1*Fi*Fj*lnMuR-2*(C1P1Fi*Fj+C1Fi*P1Fj+C1Fj*P1Fi*C1P1Fi*Fj)
        +2*P1Square*lnMuF-2*P2Fi*Fj-2*P2Fj*Fi;
    double resB2 = 2*beta0*Fi*Fj-2*(P1Fi*Fj+Fi*P1Fj);
    double resBeta0 = 6*(C1Fi*Fj+C1Fj*Fi)-P1Square*(lnMuF+2*lnMuR)+2*P2Fi*Fj+2*P2Fj*Fi;
    double resBeta1 = 2*(C1Fi*Fj+C1Fj*Fi-(P1Fi*Fj+P1Fj*Fi)*lnMuR);
    double resOther = -4.0/3.0*(C1P1P1Fi*Fj+C1P1Fi*P1Fj+P1P1Fi*C1Fj+C1P1P1Fj*Fi+C1P1Fj*P1Fi+P1P1Fj*C1Fi)-2*(P1P2Fi*Fj+P1Fi*P2Fj+P2Fi*P1Fj+P1P2Fj*Fi);

    return resA12*pow(A1Coeff,2)+resA1*A1Coeff+resA2*A2Coeff[nf-3]+resA3*A3Coeff[nf-3]+resB12*pow(B1Coeff[nf-3],2)+resB1*B1Coeff[nf-3]+resB2*B2Coeff[nf-3]
        +resBeta0*beta0+resBeta1*beta1+resOther;
}

double Process::C30(int i, int j, int nf, double x1, double x2, double muR, double Q, double muF) {
    double CA = 3, CF = 4.0/3.0;
    double ZETA3 = 1.20205690315959;
    double ZETA5 = 1.03692775514337;
    double beta0 = (11*CA-2*nf)/12.0;
    double beta1 = (17*CA*CA-5*CA*nf-3*CF*nf)/6.0;
    double P1Fi = P1ConvF(i,x1,muF);
    double P1Fj = P1ConvF(j,x2,muF);
    double P2Fi = P2ConvF(i,x1,muF);
    double P2Fj = P2ConvF(j,x2,muF);
    double P3Fi = P3ConvF(i,x1,muF);
    double P3Fj = P3ConvF(j,x2,muF);
    double P1P1Fi = P1P1ConvF(i,x1,muF);
    double P1P1Fj = P1P1ConvF(j,x2,muF);
    double P1P2Fi = P1P1ConvF(i,x1,muF);
    double P1P2Fj = P1P1ConvF(j,x2,muF);
    double P1P1P1Fi = P1P1P1ConvF(i,x1,muF);
    double P1P1P1Fj = P1P1P1ConvF(j,x2,muF);
    double C1Fi = C1ConvF(i,x1,muF);
    double C2Fi = C2ConvF(i,x1,muF);
    double C1Fj = C1ConvF(j,x2,muF);
    double C1P1Fi = C1P1ConvF(i,x1,muF);
    double C1P1Fj = C1P1ConvF(j,x2,muF);
    double C1P2Fi = C1P2ConvF(i,x1,muF);
    double C1P2Fj = C1P2ConvF(j,x2,muF);
    double C2P1Fi = C2P1ConvF(i,x1,muF);
    double C2P1Fj = C2P1ConvF(j,x2,muF);
    double C1P1P1Fi = C1P1P1ConvF(i,x1,muF);
    double C1P1P1Fj = C1P1P1ConvF(j,x2,muF);
    double lnMuF = 2*log(muF/Q);
    double lnMuR = 2*log(muR/Q);
    double Fi = pdf -> Apdf(i,x1,muF);
    double Fj = pdf -> Apdf(j,x2,muF);

    double res = -3*pow(A1Coeff,3)*ZETA5*Fi*Fj+2*pow(A1Coeff,2)*beta0*ZETA3*Fi*Fj*lnMuR;
    res += 2*pow(A1Coeff,2)*ZETA3*C1Fi*Fj-2*pow(A1Coeff,2)*ZETA3*P1Fi*Fj*lnMuF;
    res += 2*A1Coeff*A2Coeff[nf-3]*ZETA3*Fi*Fj-2*A1Coeff*pow(B1Coeff[nf-3],2)*ZETA3*Fi*Fj;
    res += 14.0/3.0*A1Coeff*B1Coeff[nf-3]*ZETA3*Fi*Fj-8*A1Coeff*B1Coeff[nf-3]*ZETA3*P1Fi*Fj;
    res += 28.0/3.0*A1Coeff*beta0*P1Fi*Fj+2*A1Coeff*beta1*ZETA3*Fi*Fj;
    res += -4*A1Coeff*ZETA3*(P1P1Fi*Fj+P1Fi*P1Fj)+2*B1Coeff[nf-3]*beta0*C1Fi*Fj*lnMuR;
    res += -2*B1Coeff[nf-3]*beta0*P1Fi*Fj*lnMuF*lnMuR+0.5*B1Coeff[nf-3]*beta0*P1Fi*Fj*pow(lnMuF,2);
    res += -0.5*B1Coeff[nf-3]*beta1*Fi*Fj*pow(lnMuR,2)+0.5*B1Coeff[nf-3]*C1Fi*C1Fj;
    res += B1Coeff[nf-3]*(C1Fi*P1Fj+C1P1Fi*Fj)*lnMuF+B1Coeff[nf-3]*C2Fi*Fj;
    res += 0.5*B1Coeff[nf-3]*(P1P1Fi*Fj+P1Fi*P1Fj)*pow(lnMuF,2)-B1Coeff[nf-3]*P2Fi*Fj*lnMuF;
    res += B2Coeff[nf-3]*beta0*Fi*Fj*lnMuR+B2Coeff[nf-3]*C1Fi*Fj;
    res += -B2Coeff[nf-3]*P1Fi*Fj*lnMuF+0.5*B3Coeff[nf-3]*Fi*Fj-beta0*C1Fi*C1Fj;
    res += beta0*(C1P1Fi*Fj+C1Fi*P1Fj)*lnMuF+2*beta0*(C1P1Fi*Fj+C1Fi*P1Fj)*lnMuR;
    res += -2*beta0*C2Fi*Fj-2*beta0*(P1P1Fi*Fj+P1Fi*P1Fj)*lnMuF*lnMuR;
    res += 0.5*beta0*(P1P1Fi*Fj+P1Fi*P1Fj)*lnMuF*lnMuF+2*beta0*P2Fi*Fj*lnMuR;
    res += 2*beta1*C1Fi*Fj*lnMuR-beta1*P1Fi*Fj*lnMuR*lnMuR;
    res += C1P1Fi*C1Fj-4.0/3.0*(C1P1P1Fi*Fj+C1P1Fi*P1Fj+C1Fi*P1P1Fj)*lnMuF;
    res += C1P2Fi*Fj+C1Fi*P2Fj+C2P1Fi*Fj+C2Fi*P1Fj+(P1P1P1Fi*Fj+P1P1Fi*P1Fj)*lnMuF*lnMuF;
    res += -4.0/3.0*(2*P1P2Fi*Fj+P2Fi*P1Fj)*lnMuF+P3Fi*Fj;

    return res;
}
