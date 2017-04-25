#include "Process.hh"
#include "Utility.hh"

// Driver code for preforming the asymptotic calculation piece
std::vector<double> Process::FixedOrder(std::vector<double> Point) {
    std::vector<double> FO(nModesAsym);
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
        if(std::abs(y) > yMax) return FO;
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
        return FO;
    }

    double amu = C4*Q;

    FO = GetFO(x1,x2,amu,Qt);
    SetCoupling(Q);

    for(int i = 0; i < nModesAsym; i++) FO[i] *= hbarc2/ECM/ECM*coupl;
    if(nModesAsym > 1 && std::abs(FO[1]/FO[0]) < 1E-16) FO[1] = 0; // Set FO[1] to 0 if numerical calculation results in a very small non-zero result
    return FO;
}

double Process::testFixedOrder() {
    double x = 0.011398524999;
    double dlnQ = 2*log(91.18/0.1);
    std::cout << dlnQ << std::endl;
    std::cout << "1P2: " << P12(2,-2,5,x,x,91.18,91.18,91.18) << std::endl;
    std::cout << "1P1: " << P11(2,-2,5,x,x,91.18,91.18,91.18) << std::endl;
    std::cout << "1P0: " << P10(2,-2,5,x,x,91.18,91.18,91.18) << std::endl;
    std::cout << "2P4: " << P24(2,-2,5,x,x,91.18,91.18,91.18) << std::endl;
    std::cout << "2P3: " << P23(2,-2,5,x,x,91.18,91.18,91.18) << std::endl;
    std::cout << "2P2: " << P22(2,-2,5,x,x,91.18,91.18,91.18) << std::endl;
    std::cout << "2P1: " << P21(2,-2,5,x,x,91.18,91.18,91.18) << std::endl;
    std::cout << "2P0: " << P20(2,-2,5,x,x,91.18,91.18,91.18) << std::endl;
    std::cout << "a_s tot: " << (P12(2,-2,5,x,x,91.18,91.18,91.18)*dlnQ*dlnQ+P11(2,-2,5,x,x,91.18,91.18,91.18)*dlnQ+P10(2,-2,5,x,x,91.18,91.18,91.18))*pdf->Alpi(91.18) << std::endl;
    std::cout << "a_s^2 tot: " << (P24(2,-2,5,x,x,91.18,91.18,91.18)*pow(dlnQ,4)
                                  +P23(2,-2,5,x,x,91.18,91.18,91.18)*pow(dlnQ,3)
                                  +P22(2,-2,5,x,x,91.18,91.18,91.18)*pow(dlnQ,2)
                                  +P21(2,-2,5,x,x,91.18,91.18,91.18)*dlnQ
                                  +P20(2,-2,5,x,x,91.18,91.18,91.18))*pow(pdf->Alpi(91.18),2) << std::endl;

    std::vector<double> Point {90.00, 1.004, 0};
    std::vector<double> qtList = {0.09106,0.1006,0.1112,0.1229,0.1358,0.1501,0.1659,0.1834,0.2027,0.224,0.2475,0.2736,0.3023,0.3341,0.3693,0.4081,0.451,0.4985,0.5509,0.6088,0.6729,0.7436,0.8218,0.9083,1.004,1.109,1.226,1.355,1.497,1.655,1.829,2.021,2.234,2.469,2.729,3.016,3.333,3.683,4.071,4.499,4.972,5.495,6.073,6.711,7.417,8.197,9.059,10.01,11.06,12.23,13.51,14.94,16.51,18.24,19.56,20.16,21.73,22.28,23.87,24.63,25.49,26.34,26.8,27.22,28.0,28.45,29.0,29.56,29.75,30.08,30.75,31.48,32.0,32.46,32.75,33.24,34,34.5,35,36.74,37.25,38,39,40.6,41,42,43,44.87,45,46,47,48,49.59,50,51,52,53,54.81,56,58,60.57,66.94,73.98,81.76,90.36,99.86,110.4,120,130,140,150,160,170,180,190,200,210,220,230,240,250,260,270,280,290,300};
    std::cout << std::setprecision(6) << std::fixed;
    for(int i = 0; i < qtList.size(); i++) {
        Point[1] = qtList[i];
        std::vector<double> FOvec = FixedOrder(Point);
        std::cout << Point[1] << "\t" << FOvec[0] << "\t" << FOvec[1] << std::endl;
    }
}

double Process::P12(int i, int j, int nf, double x1, double x2, double muR, double Q, double muF) {
    return -0.5*A1Coeff*pdf->Apdf(i,x1,muF)*pdf->Apdf(j,x2,muF);
}

double Process::P11(int i, int j, int nf, double x1, double x2, double muR, double Q, double muF) {
    return -B1Coeff[nf-3]*pdf->Apdf(i,x1,muF)*pdf->Apdf(j,x2,muF)-0.5*(P1ConvF(i,x1,muF,hoppet)*pdf->Apdf(j,x2,muF)+pdf->Apdf(i,x1,muF)*P1ConvF(j,x2,muF,hoppet));
}

double Process::P10(int i, int j, int nf, double x1, double x2, double muR, double Q, double muF) {
    return C1ConvF(i,x1,muF)*pdf->Apdf(j,x2,muF)+pdf->Apdf(i,x1,muF)*C1ConvF(j,x2,muF);
}

double Process::P24(int i, int j, int nf, double x1, double x2, double muR, double Q, double muF) {
    return 1.0/8.0*pow(A1Coeff,2)*pdf->Apdf(i,x1,muF)*pdf->Apdf(j,x2,muF);
}

double Process::P23(int i, int j, int nf, double x1, double x2, double muR, double Q, double muF) {
    double f1f2 = pdf->Apdf(i,x1,muF)*pdf->Apdf(j,x2,muF);
    double CA = 3;
    double beta0 = (11*CA-2*nf)/6.0;
    return (0.5*A1Coeff*B1Coeff[nf-3]-1.0/6.0*A1Coeff*beta0)*f1f2
        +0.25*A1Coeff*(P1ConvF(i,x1,muF,hoppet)*pdf->Apdf(j,x2,muF)+pdf->Apdf(i,x1,muF)*P1ConvF(j,x2,muF,hoppet));
}

double Process::P22(int i, int j, int nf, double x1, double x2, double muR, double Q, double muF) {
    double f1f2 = pdf->Apdf(i,x1,muF)*pdf->Apdf(j,x2,muF);
    double CA = 3;
    double beta0 = (11*CA-2*nf)/6.0;
    return -0.25*A1Coeff*beta0*2*log(muR/Q)*f1f2
        -0.5*A1Coeff*(C1ConvF(i,x1,muF)*pdf->Apdf(j,x2,muF)+C1ConvF(j,x2,muF)*pdf->Apdf(i,x1,muF))
        +2*log(muF/Q)*0.25*A1Coeff*(P1ConvF(i,x1,muF,hoppet)*pdf->Apdf(j,x2,muF)+pdf->Apdf(i,x1,muF)*P1ConvF(j,x2,muF,hoppet))
        -0.5*A2Coeff[nf-3]*f1f2+0.5*pow(B1Coeff[nf-3],2)*f1f2-0.25*B1Coeff[nf-3]*beta0*f1f2
        +(0.5*B1Coeff[nf-3]-1.0/8.0*beta0)*(P1ConvF(i,x1,muF,hoppet)*pdf->Apdf(j,x2,muF)+pdf->Apdf(i,x1,muF)*P1ConvF(j,x2,muF,hoppet))
        +1.0/8.0*(P1P1ConvF(i,x1,muF,hoppet)*pdf->Apdf(j,x2,muF)+P1P1ConvF(j,x2,muF,hoppet)*pdf->Apdf(i,x1,muF))
        +0.25*P1ConvF(i,x1,muF,hoppet)*P1ConvF(j,x2,muF,hoppet);
}


double Process::P21(int i, int j, int nf, double x1, double x2, double muR, double Q, double muF) {
    double CA = 3;
    double ZETA3 = 1.20205690315959;
    double beta0 = (11*CA-2*nf)/6.0;
    double P1Fi = P1ConvF(i,x1,muF,hoppet);
    double P1Fj = P1ConvF(j,x2,muF,hoppet);
    double C1Fi = C1ConvF(i,x1,muF);
    double C1Fj = C1ConvF(j,x2,muF);
    double C1P1Fi = C1P1ConvF(i,x1,muF,hoppet);
    double C1P1Fj = C1P1ConvF(j,x2,muF,hoppet);
    double lnMuF = 2*log(muF/Q);
    double lnMuR = 2*log(muR/Q);
    double Fi = pdf -> Apdf(i,x1,muF);
    double Fj = pdf -> Apdf(j,x2,muF);
    
    return -2*pow(A1Coeff,2)*ZETA3*Fi*Fj+lnMuR*(-0.5*B1Coeff[nf-3]*beta0*Fi*Fj
        -0.25*beta0*(P1Fi*Fj+P1Fj*Fi))-B1Coeff[nf-3]*(C1Fi*Fj+C1Fj*Fi)
        +lnMuF*(0.5*B1Coeff[nf-3]*(P1Fi*Fj+P1Fj*Fi)+0.25*(P1P1ConvF(i,x1,muF,hoppet)*Fj+P1P1ConvF(j,x2,muF,hoppet)*Fi)
        +0.5*P1Fi*P1Fj)-B2Coeff[nf-3]*Fi*Fj+0.5*beta0*(C1Fi*Fj+C1Fj*Fi)-0.5*(C1Fi*P1Fj+C1Fj*P1Fi)
        -0.5*(C1P1Fi*Fj+C1P1Fj*Fi)-0.25*(P2ConvF(i,x1,muF,hoppet)*Fj+P2ConvF(j,x2,muF,hoppet)*Fi);
}


double Process::P20(int i, int j, int nf, double x1, double x2, double muR, double Q, double muF) {
    double CA = 3;
    double ZETA3 = 1.20205690315959;
    double beta0 = (11*CA-2*nf)/6.0;
    double P1Fi = P1ConvF(i,x1,muF,hoppet);
    double P1Fj = P1ConvF(j,x2,muF,hoppet);
    double C1Fi = C1ConvF(i,x1,muF);
    double C1Fj = C1ConvF(j,x2,muF);
    double C1P1Fi = C1P1ConvF(i,x1,muF,hoppet);
    double C1P1Fj = C1P1ConvF(j,x2,muF,hoppet);
    double lnMuF = 2*log(muF/Q);
    double lnMuR = 2*log(muR/Q);
    double Fi = pdf -> Apdf(i,x1,muF);
    double Fj = pdf -> Apdf(j,x2,muF);

    return A1Coeff*ZETA3*((-2*B1Coeff[nf-3]+2.0/3.0*beta0)*Fi*Fj-P1Fi*Fj-P1Fj*Fi)
        +C1Fi*C1Fj+GetC2ConvF(i,x1,muF)*Fj+GetC2ConvF(j,x2,muF)*Fi
        +lnMuF*(0.5*beta0*(C1Fi*Fj+C1Fj*Fi)-0.5*(C1Fi*P1Fj+C1Fj*P1Fi+C1P1Fi*Fj+C1P1Fj*Fi)
                -0.25*(P2ConvF(i,x1,muF,hoppet)*Fj+P2ConvF(j,x2,muF,hoppet)*Fi))
        +lnMuF*lnMuR*(-0.25*beta0*(P1Fi*Fj+P1Fj*Fi))
        +pow(lnMuF,2)*(1.0/8.0*(beta0*(P1Fi*Fj+P1Fj*Fi)+P1P1ConvF(i,x1,muF,hoppet)*Fj+P1P1ConvF(j,x2,muF,hoppet)*Fi)+0.25*P1Fi*P1Fj);
}




