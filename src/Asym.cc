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

// Function to test out each individual asymptotic piece
double Process::testAsym() {
    double x = 0.011398524999;
    std::cout << C1P1ConvF(2,x,91.19) << std::endl;
    double dlnQ = 2*log(91.18/10);
    std::cout << P2ConvF(1, 0.011398524999, 91.19) << std::endl;
    std::cout << P2ConvF(2, 0.011398524999, 91.19) << std::endl;
    std::cout << P2ConvF(3, 0.011398524999, 91.19) << std::endl;
    std::cout << P2ConvF(4, 0.011398524999, 91.19) << std::endl;
    std::cout << P2ConvF(5, 0.011398524999, 91.19) << std::endl;
    std::cout << "1C1: " << C11(2,-2,5,x,x,91.18,91.18,91.18) << std::endl;
    std::cout << "1C0: " << C10(2,-2,5,x,x,91.18,91.18,91.18) << std::endl;
    std::cout << "2C3: " << C23(2,-2,5,x,x,91.18,91.18,91.18) << std::endl;
    std::cout << "2C2: " << C22(2,-2,5,x,x,91.18,91.18,91.18) << std::endl;
    std::cout << "2C1: " << C21(2,-2,5,x,x,91.18,91.18,91.18) << std::endl;
    std::cout << "2C0: " << C20(2,-2,5,x,x,91.18,91.18,91.18) << std::endl;
    std::cout << "3C5: " << C35(2,-2,5,x,x,91.18,91.18,91.18) << std::endl;
    std::cout << "3C4: " << C34(2,-2,5,x,x,91.18,91.18,91.18) << std::endl;
    std::cout << "3C3: " << C33(2,-2,5,x,x,91.18,91.18,91.18) << std::endl;
    std::cout << "3C2: " << C32(2,-2,5,x,x,91.18,91.18,91.18) << std::endl;
    std::cout << "3C1: " << C31(2,-2,5,x,x,91.18,91.18,91.18) << std::endl;
    std::cout << "3C0: " << C30(2,-2,5,x,x,91.18,91.18,91.18) << std::endl;
    std::cout << "a_s tot: " << (C11(2,-2,5,x,x,91.18,91.18,91.18)*dlnQ+C10(2,-2,5,x,x,91.18,91.18,91.18))*pdf->Alpi(91.18)/2.0 << std::endl;
    std::cout << "a_s^2 tot: " << (C23(2,-2,5,x,x,91.18,91.18,91.18)*pow(dlnQ,3)
                                  +C22(2,-2,5,x,x,91.18,91.18,91.18)*pow(dlnQ,2)
                                  +C21(2,-2,5,x,x,91.18,91.18,91.18)*dlnQ
                                  +C20(2,-2,5,x,x,91.18,91.18,91.18))*pow(pdf->Alpi(91.18),2)/4.0 << std::endl;
    std::cout << "a_s^3 tot: " << (C35(2,-2,5,x,x,91.18,91.18,91.18)*pow(dlnQ,5)
                                  +C34(2,-2,5,x,x,91.18,91.18,91.18)*pow(dlnQ,4)
                                  +C33(2,-2,5,x,x,91.18,91.18,91.18)*pow(dlnQ,3)
                                  +C32(2,-2,5,x,x,91.18,91.18,91.18)*pow(dlnQ,2)
                                  +C31(2,-2,5,x,x,91.18,91.18,91.18)*dlnQ
                                  +C30(2,-2,5,x,x,91.18,91.18,91.18))*pow(pdf->Alpi(91.18),3)/8.0 << std::endl;
}

//In the following functions, the notation is as follows Cnm, where n is the power of alpha_s, and m is the power of the log(Q^2/q_t^2)
// This is the term proportional alpha_s Log(Q^2/q_t^2)
double Process::C11(int i, int j, int nf, double x1, double x2, double muR, double Q, double muF) {
    if(std::abs(i)!=std::abs(j)) return 0;
    return 2*A1Coeff*pdf->Apdf(i,x1,muF)*pdf->Apdf(j,x2,muF);
}

// This is the term proportional alpha_s Log^0(Q^2/q_t^2)
double Process::C10(int i, int j, int nf, double x1, double x2, double muR, double Q, double muF) {
    double res = 0;
    if(std::abs(i)==std::abs(j)) res = 2*B1Coeff[nf-3]*pdf->Apdf(i,x1,muF)*pdf->Apdf(j,x2,muF);
    return res + P1ConvF(i,x1,muF)*pdf->Apdf(j,x2,muF) + pdf->Apdf(i,x1,muF)*P1ConvF(j,x2,muF);
}

// This is the term proportional alpha_s^2 Log^3(Q^2/q_t^2)
double Process::C23(int i, int j, int nf, double x1, double x2, double muR, double Q, double muF) {
    return -2*A1Coeff*A1Coeff*pdf->Apdf(i,x1,muF)*pdf->Apdf(j,x2,muF);
}

// This is the term proportional alpha_s^2 Log^2(Q^2/q_t^2)
double Process::C22(int i, int j, int nf, double x1, double x2, double muR, double Q, double muF) {
    double CA = 3;
    double beta0 = (11*CA-2*nf)/6.0;

    double res = (-6*A1Coeff*B1Coeff[nf-3]+4*A1Coeff*beta0)*pdf->Apdf(i,x1,muF)*pdf->Apdf(j,x2,muF);

    return res - 3*A1Coeff*(P1ConvF(i,x1,muF)*pdf->Apdf(j,x2,muF) + pdf->Apdf(i,x1,muF)*P1ConvF(j,x2,muF));
}

// This is the term proportional alpha_s^2 Log(Q^2/q_t^2)
double Process::C21(int i, int j, int nf, double x1, double x2, double muR, double Q, double muF) {
    double CA = 3;
    double beta0 = (11*CA-2*nf)/6.0;
    double P1Fi = P1ConvF(i,x1,muF);
    double P1Fj = P1ConvF(j,x2,muF);
    double Fi = pdf -> Apdf(i,x1,muF);
    double Fj = pdf -> Apdf(j,x2,muF);

    double res = (-4*B1Coeff[nf-3]*B1Coeff[nf-3]+4*A2Coeff[nf-3]+4*beta0*A1Coeff*2*log(muR/Q)+4*beta0*B1Coeff[nf-3])*Fi*Fj;
    res += A1Coeff*(4*C1ConvF(i,x1,muF)*Fj-4*P1Fi*Fj*log(muF/Q)+(4*C1ConvF(j,x2,muF)*Fi-4*P1Fj*Fi*log(muF/Q)));
    res += -4*B1Coeff[nf-3]*P1Fi*Fj-P1Fi*P1Fj-(P1P1ConvF(i,x1,muF)-2*beta0*P1Fi)*Fj;
    res += -4*B1Coeff[nf-3]*P1Fj*Fi-P1Fi*P1Fj-(P1P1ConvF(j,x2,muF)-2*beta0*P1Fj)*Fi;

    return res;
}

// This is the term proportional alpha_s^2 Log^0(Q^2/q_t^2)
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

    double res = 8*(ZETA3*A1Coeff*A1Coeff+0.5*B2Coeff[nf-3]+0.5*beta0*B1Coeff[nf-3]*lnMuR)*Fi*Fj;
    res += 2*C1Fi*P1Fj+2*C1Fj*P1Fi+B1Coeff[nf-3]*((4*C1Fi-2*P1Fi*lnMuF)*Fj+(4*C1Fj-2*P1Fj*lnMuF)*Fi);
    res += -2*P1Fi*P1Fj*lnMuF + 2*beta0*P1Fi*lnMuR*Fj + 2*beta0*P1Fj*lnMuR*Fi;
    res += -4*beta0*C1Fj*Fi-4*beta0*C1Fi*Fj+2*C1P1ConvF(i,x1,muF)*Fj-P1P1ConvF(i,x1,muF)*Fj*lnMuF+2*C1P1ConvF(j,x2,muF)*Fi-P1P1ConvF(j,x2,muF)*Fi*lnMuF;
    res += P2ConvF(i,x1,muF)*Fj + P2ConvF(j,x2,muF)*Fi;

    return res;
}

// This is the term proportional alpha_s^3 Log^5(Q^2/q_t^2)
double Process::C35(int i, int j, int nf, double x1, double x2, double muR, double Q, double muF) {
    if(std::abs(i)!=std::abs(j)) return 0;
    return 1.0/8.0*pow(A1Coeff,3)*pdf->Apdf(i,x1,muF)*pdf->Apdf(j,x2,muF);
}

// This is the term proportional alpha_s^3 Log^4(Q^2/q_t^2)
double Process::C34(int i, int j, int nf, double x1, double x2, double muR, double Q, double muF) {
    double CA = 3;
    double beta0 = (11*CA-2*nf)/6.0;

    double res = 0;
    if(std::abs(i)==std::abs(j)) res = (1.0/8.0*B1Coeff[nf-3]-1.0/6.0*beta0)*pdf->Apdf(i,x1,muF)*pdf->Apdf(j,x2,muF);
    return 5*pow(A1Coeff,2)*(res+1.0/8.0*(P1ConvF(i,x1,muF)*pdf->Apdf(j,x2,muF)+P1ConvF(j,x2,muF)*pdf->Apdf(i,x1,muF)));
}

// This is the term proportional alpha_s^3 Log^3(Q^2/q_t^2)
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

// This is the term proportional alpha_s^3 Log^2(Q^2/q_t^2)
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

// This is the term proportional alpha_s^3 Log(Q^2/q_t^2)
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

// This is the term proportional alpha_s^3 Log^0(Q^2/q_t^2)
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
