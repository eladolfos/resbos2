#include "Process.hh"
#include "Utility.hh"

std::vector<double> Process::Asym(double Q, double Qt, double y) {
    std::vector<double> asym(2);
    double yMax = YMaximum(Q,Qt);

    if(y > yMax) {
        return asym;
    }

    double x1, x2;

    if(kinCorr == 0) {
        x1 = Q/ECM*exp(y);
        x2 = Q/ECM/exp(y);
    } else if(kinCorr == 1) {
        x1 = sqrt(Q*Q+Qt*Qt)/ECM*exp(y);
        x2 = sqrt(Q*Q+Qt*Qt)/ECM/exp(y);
    }

    if(x1 > 1 || x2 > 1) {
        return asym;
    }

    C4 = 1;
    double amu = C4*Q;

    int nfEff = pdf -> NFL(amu);
    std::map<std::string, double> coeff = ABSetup(nfEff);
    double aSud = coeff["A1"]*log(amu*amu/(Qt*Qt))+coeff["B1"];

    asym = GetAsym(x1,x2,amu,Qt);
    for(int i = 0; i < 2; i++) asym[i] *= hbarc2*pdf->Alpi(amu)/Qt/ECM/ECM*coupl;
    if(std::abs(asym[1]/asym[0]) < 1E-16) asym[1] = 0;
    return asym;
}

