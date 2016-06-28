#include "Process.hh"
#include "Utility.hh"

std::vector<double> Process::Asym(double Q, double Qt, double y) {
    std::vector<double> asym(2);
    double yMax = YMaximum(Q,Qt);

    if(std::abs(y) > yMax) {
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

    asym = GetAsym(x1,x2,amu,Qt);
    for(int i = 0; i < nModesAsym; i++) asym[i] *= hbarc2*pdf->Alpi(amu)/Qt/ECM/ECM*coupl;
    if(nModesAsym > 1 && std::abs(asym[1]/asym[0]) < 1E-16) asym[1] = 0;
    return asym;
}

