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
    mode = "Asym";
    double x = 0.011398524999;
    double xTest = 1.125E-2;
    double amu=90;
    std::cout << pdf -> Apdf(2,xTest,amu) << " " << P2ConvF(2,xTest,amu) << " " << P1P1ConvF(2,xTest,amu) << " " << C1P1ConvF(2,xTest,amu) << " " << C1ConvF(2,xTest,amu) << " " << P1ConvF(2,xTest,amu) << std::endl;
    double dlnQ = 2*log(90.00/10);
    std::cout << P2ConvF(1, 0.011398524999, 91.19) << std::endl;
    std::cout << P2ConvF(2, 0.011398524999, 91.19) << std::endl;
    std::cout << P2ConvF(3, 0.011398524999, 91.19) << std::endl;
    std::cout << P2ConvF(4, 0.011398524999, 91.19) << std::endl;
    std::cout << P2ConvF(5, 0.011398524999, 91.19) << std::endl;
    std::cout << "1C1: " << C11(2,-2,5,xTest,xTest,91.18) << std::endl;
    std::cout << "1C0: " << C10(2,-2,5,xTest,xTest,91.18) << std::endl;
    std::cout << "2C3: " << C23(2,-2,5,xTest,xTest,91.18) << std::endl;
    std::cout << "2C2: " << C22(2,-2,5,xTest,xTest,91.18) << std::endl;
    std::cout << "2C1: " << C21(2,-2,5,xTest,xTest,91.18) << std::endl;
    std::cout << "2C0: " << C20(2,-2,5,xTest,xTest,91.18) << std::endl;
    std::cout << "3C5: " << C35(2,-2,5,x,x,90.00) << std::endl;
    std::cout << "3C4: " << C34(2,-2,5,x,x,90.00) << std::endl;
    std::cout << "3C3: " << C33(2,-2,5,x,x,90.00) << std::endl;
    std::cout << "3C2: " << C32(2,-2,5,x,x,90.00) << std::endl;
    std::cout << "3C1: " << C31(2,-2,5,x,x,90.00) << std::endl;
    std::cout << "3C0: " << C30(2,-2,5,x,x,90.00) << std::endl;
    std::cout << "a_s tot: " << (C11(2,-2,5,x,x,90.00)*dlnQ+C10(2,-2,5,x,x,90.00))*pdf->Alpi(90.00) << std::endl;
    std::cout << "a_s^2 tot: " << (C23(2,-2,5,x,x,90.00)*pow(dlnQ,3)
                                  +C22(2,-2,5,x,x,90.00)*pow(dlnQ,2)
                                  +C21(2,-2,5,x,x,90.00)*dlnQ
                                  +C20(2,-2,5,x,x,90.00))*pow(pdf->Alpi(90.00),2) << std::endl;
    std::cout << "a_s^3 tot: " << (C35(2,-2,5,x,x,90.00)*pow(dlnQ,5)
                                  +C34(2,-2,5,x,x,90.00)*pow(dlnQ,4)
                                  +C33(2,-2,5,x,x,90.00)*pow(dlnQ,3)
                                  +C32(2,-2,5,x,x,90.00)*pow(dlnQ,2)
                                  +C31(2,-2,5,x,x,90.00)*dlnQ
                                  +C30(2,-2,5,x,x,90.00))*pow(pdf->Alpi(90.00),3) << std::endl;
    std::vector<double> Point {90.00, 1.004, 0};
    std::vector<double> qtList = {0.09106,0.1006,0.1112,0.1229,0.1358,0.1501,0.1659,0.1834,0.2027,0.224,0.2475,0.2736,0.3023,0.3341,0.3693,0.4081,0.451,0.4985,0.5509,0.6088,0.6729,0.7436,0.8218,0.9083,1.004,1.109,1.226,1.355,1.497,1.655,1.829,2.021,2.234,2.469,2.729,3.016,3.333,3.683,4.071,4.499,4.972,5.495,6.073,6.711,7.417,8.197,9.059,10.01,11.06,12.23,13.51,14.94,16.51,18.24,19.56,20.16,21.73,22.28,23.87,24.63,25.49,26.34,26.8,27.22,28.0,28.45,29.0,29.56,29.75,30.08,30.75,31.48,32.0,32.46,32.75,33.24,34,34.5,35,36.74,37.25,38,39,40.6,41,42,43,44.87,45,46,47,48,49.59,50,51,52,53,54.81,56,58,60.57,66.94,73.98,81.76,90.36,99.86,110.4,120,130,140,150,160,170,180,190,200,210,220,230,240,250,260,270,280,290,300};
    std::cout << std::setprecision(6) << std::fixed;
    int temp = AOrder;
    for(int i = 0; i < qtList.size(); i++) {
        Point[1] = qtList[i];
        AOrder = 1;
        std::vector<double> LO = Asym(Point);
        AOrder = 2;
        std::vector<double> NLO = Asym(Point);
        AOrder = 3;
        std::vector<double> NNLO = Asym(Point);
        std::cout << Point[1] << "\t" << LO[0] << "\t" << NLO[0] << "\t" << NNLO[0] << "\t" << NLO[0]/LO[0] << "\t" << NNLO[0]/NLO[0] << std::endl;
    }
    AOrder = temp;
}

double Process::C11(int i, int j, int nf, double x1, double x2, double Q) {
    return 2*A1Coeff*pdf->Apdf(i,x1,Q)*pdf->Apdf(j,x2,Q);
}

double Process::C10(int i, int j, int nf, double x1, double x2, double Q) {
    double res = 2*B1Coeff[nf-3]*pdf->Apdf(i,x1,Q)*pdf->Apdf(j,x2,Q);
    return res + P1ConvF(i,x1,Q)*pdf->Apdf(j,x2,Q) + pdf->Apdf(i,x1,Q)*P1ConvF(j,x2,Q);
}

double Process::C23(int i, int j, int nf, double x1, double x2, double Q) {
    double Fi = pdf -> Apdf(i,x1,Q);
    double Fj = pdf -> Apdf(j,x2,Q);
    return -(pow(A1Coeff,2)*Fi*Fj);
}

double Process::C22(int i, int j, int nf, double x1, double x2, double Q) {
    double CA = 3;
    double beta0 = (11*CA-2*nf)/12.0;
    double Fi = pdf -> Apdf(i,x1,Q);
    double Fj = pdf -> Apdf(j,x2,Q);
    double P1Fi = P1ConvF(i,x1,Q);
    double P1Fj = P1ConvF(j,x2,Q);

    return -3*A1Coeff*B1Coeff[nf-3]*Fi*Fj + 2*A1Coeff*beta0*Fi*Fj - (3*A1Coeff*Fj*P1Fi)/2. - (3*A1Coeff*Fi*P1Fj)/2.;
}

double Process::C21(int i, int j, int nf, double x1, double x2, double Q) {
    double CA = 3;
    double beta0 = (11*CA-2*nf)/12.0;
    double Fi = pdf -> Apdf(i,x1,Q);
    double Fj = pdf -> Apdf(j,x2,Q);
    double P1Fi = P1ConvF(i,x1,Q);
    double P1Fj = P1ConvF(j,x2,Q);
    double C1Fi = C1ConvF(i,x1,Q);
    double C1Fj = C1ConvF(j,x2,Q);
    double P1P1Fi = P1P1ConvF(i,x1,Q);
    double P1P1Fj = P1P1ConvF(j,x2,Q);

    return 2*A1Coeff*C1Fj*Fi + 2*A1Coeff*C1Fi*Fj + 2*A2Coeff[nf-3]*Fi*Fj - 2*pow(B1Coeff[nf-3],2)*Fi*Fj + 2*B1Coeff[nf-3]*beta0*Fi*Fj - 2*B1Coeff[nf-3]*Fj*P1Fi + beta0*Fj*P1Fi - 2*B1Coeff[nf-3]*Fi*P1Fj + beta0*Fi*P1Fj - 
   P1Fi*P1Fj - (Fj*P1P1Fi)/2. - (Fi*P1P1Fj)/2.;
}

double Process::C20(int i, int j, int nf, double x1, double x2, double Q) {
    double CA = 3;
    double ZETA3 = 1.20205690315959;
    double beta0 = (11*CA-2*nf)/12.0;
    double Fi = pdf -> Apdf(i,x1,Q);
    double Fj = pdf -> Apdf(j,x2,Q);
    double P1Fi = P1ConvF(i,x1,Q);
    double P1Fj = P1ConvF(j,x2,Q);
    double P2Fi = P2ConvF(i,x1,Q);
    double P2Fj = P2ConvF(j,x2,Q);
    double C1Fi = C1ConvF(i,x1,Q);
    double C1Fj = C1ConvF(j,x2,Q);
    double C1P1Fi = C1P1ConvF(i,x1,Q);
    double C1P1Fj = C1P1ConvF(j,x2,Q);

    return 2*B1Coeff[nf-3]*C1Fj*Fi - 2*beta0*C1Fj*Fi + C1P1Fj*Fi + 2*B1Coeff[nf-3]*C1Fi*Fj - 2*beta0*C1Fi*Fj + C1P1Fi*Fj + 2*B2Coeff[nf-3]*Fi*Fj + C1Fj*P1Fi + C1Fi*P1Fj + (Fj*P2Fi)/2. + (Fi*P2Fj)/2. + 
   4*pow(A1Coeff,2)*Fi*Fj*ZETA3;
}

double Process::C35(int i, int j, int nf, double x1, double x2, double Q) {
    double Fi = pdf -> Apdf(i,x1,Q);
    double Fj = pdf -> Apdf(j,x2,Q);

    return (pow(A1Coeff,3)*Fi*Fj)/4.;
}

double Process::C34(int i, int j, int nf, double x1, double x2, double Q) {
    double CA = 3;
    double beta0 = (11*CA-2*nf)/12.0;
    double Fi = pdf -> Apdf(i,x1,Q);
    double Fj = pdf -> Apdf(j,x2,Q);
    double P1Fi = P1ConvF(i,x1,Q);
    double P1Fj = P1ConvF(j,x2,Q);

    return (5*pow(A1Coeff,2)*B1Coeff[nf-3]*Fi*Fj)/4. - (5*pow(A1Coeff,2)*beta0*Fi*Fj)/3. + (5*pow(A1Coeff,2)*Fj*P1Fi)/8. + (5*pow(A1Coeff,2)*Fi*P1Fj)/8.;
}

double Process::C33(int i, int j, int nf, double x1, double x2, double Q) {
    double CA = 3;
    double beta0 = (11*CA-2*nf)/12.0;
    double Fi = pdf -> Apdf(i,x1,Q);
    double Fj = pdf -> Apdf(j,x2,Q);
    double P1Fi = P1ConvF(i,x1,Q);
    double P1Fj = P1ConvF(j,x2,Q);
    double C1Fi = C1ConvF(i,x1,Q);
    double C1Fj = C1ConvF(j,x2,Q);
    double P1P1Fi = P1P1ConvF(i,x1,Q);
    double P1P1Fj = P1P1ConvF(j,x2,Q);

    return -(pow(A1Coeff,2)*C1Fj*Fi) - pow(A1Coeff,2)*C1Fi*Fj - 2*A1Coeff*A2Coeff[nf-3]*Fi*Fj + 2*A1Coeff*pow(B1Coeff[nf-3],2)*Fi*Fj - (14*A1Coeff*B1Coeff[nf-3]*beta0*Fi*Fj)/3. + 2*A1Coeff*pow(beta0,2)*Fi*Fj + 
   2*A1Coeff*B1Coeff[nf-3]*Fj*P1Fi - (7*A1Coeff*beta0*Fj*P1Fi)/3. + 2*A1Coeff*B1Coeff[nf-3]*Fi*P1Fj - (7*A1Coeff*beta0*Fi*P1Fj)/3. + A1Coeff*P1Fi*P1Fj + (A1Coeff*Fj*P1P1Fi)/2. + (A1Coeff*Fi*P1P1Fj)/2.;

}

double Process::C32(int i, int j, int nf, double x1, double x2, double Q) {
    double CA = 3;
    double CF = 4.0/3.0;
    double ZETA3 = 1.20205690315959;
    double beta0 = (11*CA-2*nf)/12.0;
    double beta1 = (17*CA*CA-5*CA*nf-3*CF*nf)/24.0;
    double Fi = pdf -> Apdf(i,x1,Q);
    double Fj = pdf -> Apdf(j,x2,Q);
    double P1Fi = P1ConvF(i,x1,Q);
    double P1Fj = P1ConvF(j,x2,Q);
    double P2Fi = P2ConvF(i,x1,Q);
    double P2Fj = P2ConvF(j,x2,Q);
    double P1P1Fi = P1P1ConvF(i,x1,Q);
    double P1P1Fj = P1P1ConvF(j,x2,Q);
    double P1P1P1Fi = P1P1P1ConvF(i,x1,Q);
    double P1P1P1Fj = P1P1P1ConvF(j,x2,Q);
    double C1Fi = C1ConvF(i,x1,Q);
    double C1Fj = C1ConvF(j,x2,Q);
    double C1P1Fi = C1P1ConvF(i,x1,Q);
    double C1P1Fj = C1P1ConvF(j,x2,Q);

    return -3*A1Coeff*B1Coeff[nf-3]*C1Fj*Fi+5*A1Coeff*beta0*C1Fj*Fi-3*A1Coeff*C1P1Fj*Fi/2.-3*A1Coeff*B1Coeff[nf-3]*C1Fi*Fj+5*A1Coeff*beta0*C1Fi*Fj
           -3*A1Coeff*C1P1Fi*Fj/2.-3*A2Coeff[nf-3]*B1Coeff[nf-3]*Fi*Fj+pow(B1Coeff[nf-3],3)*Fi*Fj-3*A1Coeff*B2Coeff[nf-3]*Fi*Fj
           +4*A2Coeff[nf-3]*beta0*Fi*Fj - 3*pow(B1Coeff[nf-3],2)*beta0*Fi*Fj + 2*B1Coeff[nf-3]*pow(beta0,2)*Fi*Fj + 2*A1Coeff*beta1*Fi*Fj - 
   (3*A1Coeff*C1Fj*P1Fi)/2. - (3*A2Coeff[nf-3]*Fj*P1Fi)/2. + (3*pow(B1Coeff[nf-3],2)*Fj*P1Fi)/2. - 3*B1Coeff[nf-3]*beta0*Fj*P1Fi + pow(beta0,2)*Fj*P1Fi - (3*A1Coeff*C1Fi*P1Fj)/2. - (3*A2Coeff[nf-3]*Fi*P1Fj)/2. + 
   (3*pow(B1Coeff[nf-3],2)*Fi*P1Fj)/2. - 3*B1Coeff[nf-3]*beta0*Fi*P1Fj + pow(beta0,2)*Fi*P1Fj + (3*B1Coeff[nf-3]*P1Fi*P1Fj)/2. - (3*beta0*P1Fi*P1Fj)/2. + (3*B1Coeff[nf-3]*Fj*P1P1Fi)/4. - (3*beta0*Fj*P1P1Fi)/4. + 
   (3*P1Fj*P1P1Fi)/8. + (3*B1Coeff[nf-3]*Fi*P1P1Fj)/4. - (3*beta0*Fi*P1P1Fj)/4. + (3*P1Fi*P1P1Fj)/8. + (Fj*P1P1P1Fi)/8. + (Fi*P1P1P1Fj)/8. - (3*A1Coeff*Fj*P2Fi)/4. - (3*A1Coeff*Fi*P2Fj)/4. - 
   10*pow(A1Coeff,3)*Fi*Fj*ZETA3;
}

double Process::C31(int i, int j, int nf, double x1, double x2, double Q) {
    double CA = 3;
    double CF = 4.0/3.0;
    double ZETA3 = 1.20205690315959;
    double beta0 = (11*CA-2*nf)/12.0;
    double beta1 = (17*CA*CA-5*CA*nf-3*CF*nf)/24.0;
    double Fi = pdf -> Apdf(i,x1,Q);
    double Fj = pdf -> Apdf(j,x2,Q);
    double P1Fi = P1ConvF(i,x1,Q);
    double P1Fj = P1ConvF(j,x2,Q);
    double P2Fi = P2ConvF(i,x1,Q);
    double P2Fj = P2ConvF(j,x2,Q);
    double P1P1Fi = P1P1ConvF(i,x1,Q);
    double P1P1Fj = P1P1ConvF(j,x2,Q);
    double P1P2Fi = P1P2ConvF(i,x1,Q);
    double P1P2Fj = P1P2ConvF(j,x2,Q);
    double P2P1Fi = P2P1ConvF(i,x1,Q);
    double P2P1Fj = P2P1ConvF(j,x2,Q);
    double P1P1P1Fi = P1P1P1ConvF(i,x1,Q);
    double P1P1P1Fj = P1P1P1ConvF(j,x2,Q);
    double C1Fi = C1ConvF(i,x1,Q);
    double C1Fj = C1ConvF(j,x2,Q);
    double C2Fi = GetC2ConvF(i,x1,Q);
    double C2Fj = GetC2ConvF(j,x2,Q);
    double C1P1Fi = C1P1ConvF(i,x1,Q);
    double C1P1Fj = C1P1ConvF(j,x2,Q);
    double C1P1P1Fi = C1P1P1ConvF(i,x1,Q);
    double C1P1P1Fj = C1P1P1ConvF(j,x2,Q);

    return 2*A1Coeff*C1Fi*C1Fj + 2*A2Coeff[nf-3]*C1Fj*Fi - 2*pow(B1Coeff[nf-3],2)*C1Fj*Fi + 6*B1Coeff[nf-3]*beta0*C1Fj*Fi - 4*pow(beta0,2)*C1Fj*Fi - 2*B1Coeff[nf-3]*C1P1Fj*Fi + 3*beta0*C1P1Fj*Fi - (C1P1P1Fj*Fi)/2. + 
   2*A1Coeff*C2Fj*Fi + 2*A2Coeff[nf-3]*C1Fi*Fj - 2*pow(B1Coeff[nf-3],2)*C1Fi*Fj + 6*B1Coeff[nf-3]*beta0*C1Fi*Fj - 4*pow(beta0,2)*C1Fi*Fj - 2*B1Coeff[nf-3]*C1P1Fi*Fj + 3*beta0*C1P1Fi*Fj - (C1P1P1Fi*Fj)/2. + 
   2*A1Coeff*C2Fi*Fj + 2*A3Coeff[nf-3]*Fi*Fj - 4*B1Coeff[nf-3]*B2Coeff[nf-3]*Fi*Fj + 4*B2Coeff[nf-3]*beta0*Fi*Fj + 2*B1Coeff[nf-3]*beta1*Fi*Fj - 2*B1Coeff[nf-3]*C1Fj*P1Fi + 3*beta0*C1Fj*P1Fi - C1P1Fj*P1Fi - 2*B2Coeff[nf-3]*Fj*P1Fi + 
   beta1*Fj*P1Fi - 2*B1Coeff[nf-3]*C1Fi*P1Fj + 3*beta0*C1Fi*P1Fj - C1P1Fi*P1Fj - 2*B2Coeff[nf-3]*Fi*P1Fj + beta1*Fi*P1Fj - (C1Fj*P1P1Fi)/2. - (C1Fi*P1P1Fj)/2. - (Fj*P1P2Fi)/4. - (Fi*P1P2Fj)/4. - 
   B1Coeff[nf-3]*Fj*P2Fi + beta0*Fj*P2Fi - (P1Fj*P2Fi)/2. - B1Coeff[nf-3]*Fi*P2Fj + beta0*Fi*P2Fj - (P1Fi*P2Fj)/2. - (Fj*P2P1Fi)/4. - (Fi*P2P1Fj)/4. - 20*pow(A1Coeff,2)*B1Coeff[nf-3]*Fi*Fj*ZETA3 + 
   (80*pow(A1Coeff,2)*beta0*Fi*Fj*ZETA3)/3. - 10*pow(A1Coeff,2)*Fj*P1Fi*ZETA3 - 10*pow(A1Coeff,2)*Fi*P1Fj*ZETA3;
}

double Process::C30(int i, int j, int nf, double x1, double x2, double Q) {
    double CA = 3;
    double CF = 4.0/3.0;
    double ZETA3 = 1.20205690315959;
    double ZETA5 = 1.03692775514337;
    double beta0 = (11*CA-2*nf)/12.0;
    double beta1 = (17*CA*CA-5*CA*nf-3*CF*nf)/24.0;
    double Fi = pdf -> Apdf(i,x1,Q);
    double Fj = pdf -> Apdf(j,x2,Q);
    double P1Fi = P1ConvF(i,x1,Q);
    double P1Fj = P1ConvF(j,x2,Q);
    double P2Fi = P2ConvF(i,x1,Q);
    double P2Fj = P2ConvF(j,x2,Q);
    double P3Fi = P3ConvF(i,x1,Q);
    double P3Fj = P3ConvF(j,x2,Q);
    double P1P1Fi = P1P1ConvF(i,x1,Q);
    double P1P1Fj = P1P1ConvF(j,x2,Q);
    double P1P2Fi = P1P2ConvF(i,x1,Q);
    double P1P2Fj = P1P2ConvF(j,x2,Q);
    double P2P1Fi = P2P1ConvF(i,x1,Q);
    double P2P1Fj = P2P1ConvF(j,x2,Q);
    double P1P1P1Fi = P1P1P1ConvF(i,x1,Q);
    double P1P1P1Fj = P1P1P1ConvF(j,x2,Q);
    double C1Fi = C1ConvF(i,x1,Q);
    double C1Fj = C1ConvF(j,x2,Q);
    double C2Fi = GetC2ConvF(i,x1,Q);
    double C2Fj = GetC2ConvF(j,x2,Q);
    double C1P1Fi = C1P1ConvF(i,x1,Q);
    double C1P1Fj = C1P1ConvF(j,x2,Q);
    double C1P2Fi = C1P2ConvF(i,x1,Q);
    double C1P2Fj = C1P2ConvF(j,x2,Q);
    double C2P1Fi = GetC2P1ConvF(i,x1,Q);
    double C2P1Fj = GetC2P1ConvF(j,x2,Q);
    double C1P1P1Fi = C1P1P1ConvF(i,x1,Q);
    double C1P1P1Fj = C1P1P1ConvF(j,x2,Q);

    return 2*B1Coeff[nf-3]*C1Fi*C1Fj - 4*beta0*C1Fi*C1Fj + C1Fj*C1P1Fi + C1Fi*C1P1Fj + 2*B2Coeff[nf-3]*C1Fj*Fi - 2*beta1*C1Fj*Fi + (C1P2Fj*Fi)/2. + 2*B1Coeff[nf-3]*C2Fj*Fi - 4*beta0*C2Fj*Fi + C2P1Fj*Fi + 
   2*B2Coeff[nf-3]*C1Fi*Fj - 2*beta1*C1Fi*Fj + (C1P2Fi*Fj)/2. + 2*B1Coeff[nf-3]*C2Fi*Fj - 4*beta0*C2Fi*Fj + C2P1Fi*Fj + 2*B3Coeff[nf-3]*Fi*Fj + C2Fj*P1Fi + C2Fi*P1Fj + (C1Fj*P2Fi)/2. + (C1Fi*P2Fj)/2. + 
   (Fj*P3Fi)/4. + (Fi*P3Fj)/4. + 4*pow(A1Coeff,2)*C1Fj*Fi*ZETA3 + 4*pow(A1Coeff,2)*C1Fi*Fj*ZETA3 + 8*A1Coeff*A2Coeff[nf-3]*Fi*Fj*ZETA3 - 8*A1Coeff*pow(B1Coeff[nf-3],2)*Fi*Fj*ZETA3 + 
   (56*A1Coeff*B1Coeff[nf-3]*beta0*Fi*Fj*ZETA3)/3. - 8*A1Coeff*pow(beta0,2)*Fi*Fj*ZETA3 - 8*A1Coeff*B1Coeff[nf-3]*Fj*P1Fi*ZETA3 + (28*A1Coeff*beta0*Fj*P1Fi*ZETA3)/3. - 8*A1Coeff*B1Coeff[nf-3]*Fi*P1Fj*ZETA3 + 
   (28*A1Coeff*beta0*Fi*P1Fj*ZETA3)/3. - 4*A1Coeff*P1Fi*P1Fj*ZETA3 - 2*A1Coeff*Fj*P1P1Fi*ZETA3 - 2*A1Coeff*Fi*P1P1Fj*ZETA3 - 12*pow(A1Coeff,3)*Fi*Fj*ZETA5;
}

double Process::C21Log(int i, int j, int nf, double x1, double x2, double Q, double muR, double muF) {
    double CA = 3;
    double beta0 = (11*CA-2*nf)/12.0;
    double Fi = pdf -> Apdf(i,x1,muF);
    double Fj = pdf -> Apdf(j,x2,muF);
    double P1Fi = P1ConvF(i,x1,muF);
    double P1Fj = P1ConvF(j,x2,muF);
    double lnMuR = 2*log(Q/muR);
    double lnMuF = 2*log(Q/muF);

    return -2*A1Coeff*beta0*Fi*Fj*lnMuR + lnMuF*(A1Coeff*Fj*P1Fi + A1Coeff*Fi*P1Fj);
}

double Process::C20Log(int i, int j, int nf, double x1, double x2, double Q, double muR, double muF) {
    double CA = 3;
    double ZETA3 = 1.20205690315959;
    double beta0 = (11*CA-2*nf)/12.0;
    double Fi = pdf -> Apdf(i,x1,Q);
    double Fj = pdf -> Apdf(j,x2,Q);
    double P1Fi = P1ConvF(i,x1,Q);
    double P1Fj = P1ConvF(j,x2,Q);
    double P1P1Fi = P1P1ConvF(i,x1,Q);
    double P1P1Fj = P1P1ConvF(j,x2,Q);
    double lnMuR = 2*log(Q/muR);
    double lnMuF = 2*log(Q/muF);

    return lnMuR*(-2*B1Coeff[nf-3]*beta0*Fi*Fj - beta0*Fj*P1Fi - beta0*Fi*P1Fj) + lnMuF*(B1Coeff[nf-3]*Fj*P1Fi + B1Coeff[nf-3]*Fi*P1Fj + P1Fi*P1Fj + (Fj*P1P1Fi)/2. + (Fi*P1P1Fj)/2.);
}

double Process::C33Log(int i, int j, int nf, double x1, double x2, double Q, double muR, double muF) {
    double CA = 3;
    double beta0 = (11*CA-2*nf)/12.0;
    double Fi = pdf -> Apdf(i,x1,Q);
    double Fj = pdf -> Apdf(j,x2,Q);
    double P1Fi = P1ConvF(i,x1,Q);
    double P1Fj = P1ConvF(j,x2,Q);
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
    double Fi = pdf -> Apdf(i,x1,Q);
    double Fj = pdf -> Apdf(j,x2,Q);
    double P1Fi = P1ConvF(i,x1,Q);
    double P1Fj = P1ConvF(j,x2,Q);
    double P1P1Fi = P1P1ConvF(i,x1,Q);
    double P1P1Fj = P1P1ConvF(j,x2,Q);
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
    double Fi = pdf -> Apdf(i,x1,Q);
    double Fj = pdf -> Apdf(j,x2,Q);
    double P1Fi = P1ConvF(i,x1,Q);
    double P1Fj = P1ConvF(j,x2,Q);
    double P2Fi = P2ConvF(i,x1,Q);
    double P2Fj = P2ConvF(j,x2,Q);
    double P1P1Fi = P1P1ConvF(i,x1,Q);
    double P1P1Fj = P1P1ConvF(j,x2,Q);
    double P1P1P1Fi = P1P1P1ConvF(i,x1,Q);
    double P1P1P1Fj = P1P1P1ConvF(j,x2,Q);
    double C1Fi = C1ConvF(i,x1,Q);
    double C1Fj = C1ConvF(j,x2,Q);
    double C1P1Fi = C1P1ConvF(i,x1,Q);
    double C1P1Fj = C1P1ConvF(j,x2,Q);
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
    double Fi = pdf -> Apdf(i,x1,Q);
    double Fj = pdf -> Apdf(j,x2,Q);
    double P1Fi = P1ConvF(i,x1,Q);
    double P1Fj = P1ConvF(j,x2,Q);
    double P2Fi = P2ConvF(i,x1,Q);
    double P2Fj = P2ConvF(j,x2,Q);
    double P1P1Fi = P1P1ConvF(i,x1,Q);
    double P1P1Fj = P1P1ConvF(j,x2,Q);
    double P1P2Fi = P1P2ConvF(i,x1,Q);
    double P1P2Fj = P1P2ConvF(j,x2,Q);
    double P2P1Fi = P2P1ConvF(i,x1,Q);
    double P2P1Fj = P2P1ConvF(j,x2,Q);
    double P1P1P1Fi = P1P1P1ConvF(i,x1,Q);
    double P1P1P1Fj = P1P1P1ConvF(j,x2,Q);
    double C1Fi = C1ConvF(i,x1,Q);
    double C1Fj = C1ConvF(j,x2,Q);
    double C1P1Fi = C1P1ConvF(i,x1,Q);
    double C1P1Fj = C1P1ConvF(j,x2,Q);
    double C1P1P1Fi = C1P1P1ConvF(i,x1,Q);
    double C1P1P1Fj = C1P1P1ConvF(j,x2,Q);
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







