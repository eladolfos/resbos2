#include "Process.hh"
#include "Utility.hh"

double Process::Asym(double Q, double Qt, double y) {
    double yMax = YMaximum(Q,Qt);

    if(y > yMax) {
        return 0;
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
        return 0;
    }

    C4 = 1;
    double amu = C4*Q;

    int nfEff = pdf -> NFL(amu);
    std::map<std::string, double> coeff = ABSetup(PType,nfEff);
    double aSud = coeff["A1"]*log(Q*Q/(Qt*Qt))+coeff["B1"];
    std::map<int,double> splitSud1, splitSud2;
    std::map<int,double> apdf1, apdf2;
    for(int i = 0; i < 6; i++) {
        apdf1[i] = pdf -> Apdf(i,x1,amu);
        if(i!=0) apdf1[-i] = pdf -> Apdf(-i,x1,amu);
        apdf2[i] = pdf -> Apdf(i,x2,amu);
        if(i!=0) apdf2[-i] = pdf -> Apdf(-i,x2,amu);

        splitSud1[i] = SplitSud(PType,i,x1,amu,Qt);
        if(i!=0) splitSud1[-i] = SplitSud(PType,-i,x1,amu,Qt);
        splitSud2[i] = SplitSud(PType,i,x2,amu,Qt);
        if(i!=0) splitSud2[-i] = SplitSud(PType,-i,x2,amu,Qt);
    }

    double d_db = splitSud1[1]*apdf2[-1]+splitSud1[3]*apdf2[-3]+splitSud1[5]*apdf2[-5];
    double d_db_2 = splitSud2[-1]*apdf1[1]+splitSud2[-3]*apdf1[3]+splitSud2[-5]*apdf1[5];
    double db_d = splitSud1[-1]*apdf2[1]+splitSud1[-3]*apdf2[3]+splitSud1[-5]*apdf2[5];
    double db_d_2 = splitSud2[1]*apdf1[-1]+splitSud2[3]*apdf1[-3]+splitSud2[5]*apdf1[-5];

    double asym_1 = d_db+d_db_2+db_d+db_d_2;

    double g_db = splitSud1[0]*(apdf2[-1]+apdf2[-3]+apdf2[-5]);
    double g_d = splitSud1[0]*(apdf2[1]+apdf2[3]+apdf2[5]);
    double db_g = splitSud2[0]*(apdf1[-1]+apdf1[-3]+apdf1[-5]);
    double d_g = splitSud2[0]*(apdf1[1]+apdf1[3]+apdf1[5]);

    double asym_2 = g_db + g_d + db_g + d_g;

    double asym = asym_1+asym_2;

    return hbarc2*H(amu)*asym*pdf->Alpi(amu)/Qt/ECM/ECM*coupl;
}
