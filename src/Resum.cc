#include "Process.hh"
#include "Utility.hh"

#include <chrono>

double zeroJ0[23]={1E-5,2.4048256,5.5200781,8.6537279,11.7915344,14.9309177,18.0710640,
    21.2116366,24.3524715,27.4934791,30.6346065,33.7758202,36.9170984,40.0584258,
    43.1997917,46.3411884,49.4826099,52.6240518,55.7655108,58.9069839,62.0484692,
    65.1899648,68.3314693};

double Process::Resum(double Q, double Qt, double y) {
    double yMax = YMaximum(Q,Qt);
    if(std::abs(y) > yMax) return 0;

    double x1, x2;

    kinCorr = 0;
    ECM = 8000;
    hbarc2 = 0.38937966E9;
    iNonPert = 5;
    bMax = 0.5;
    g[0] = 0.21;
    g[1] = 0.68;
    g[2] = -0.6;
    Q0 = 1.6;
    A = 3;
    B = 2;
    C = 1;
    HOrder = 1;

    if(kinCorr == 0) {
        x1 = Q/ECM*exp(y);
        x2 = Q/ECM/exp(y);
    } else if(kinCorr == 1) {
        x1 = sqrt(Q*Q+Qt*Qt)/ECM*exp(y);
        x2 = sqrt(Q*Q+Qt*Qt)/ECM/exp(y);
    }

    if(x1 > 1 || x2 > 1) return 0;

    double resTot = 0;
    double suderr = 1E-4;
    auto boundZjsudnpt = std::function<double(double)>(std::bind(&Process::Zjsudnpt,this,std::placeholders::_1,Q,Qt,x1,x2));
    Integrate zjsudnptInt(boundZjsudnpt);
    int i;
    for(i=0; i < 22; i++){
        double dnLim = zeroJ0[i];
        double upLim = zeroJ0[i+1];
        double res = zjsudnptInt.Adzint(dnLim, upLim,1E-16,1E-4,2,2);
        resTot += res;
        if(std::abs(res/resTot) < suderr && i > 0) break;
    }

    double bE = zeroJ0[i]/Qt;
    double res2 = ResumAsy(bE,x1,x2,Q*Q,Qt);

    resTot /= (2*Qt*Qt);
    std::cout << resTot << "\t" << res2 << std::endl;
    resTot += res2;

    std::cout << coupl << "\t" << hbarc2 << "\t" << resTot << "\t" << ECM << std::endl;

    return coupl*hbarc2*resTot/ECM/ECM*2*Qt*H(Q);

}

double Process::Zjsudnpt(double z, double Q, double Qt, double x1, double x2) {
    double sB = z/Qt;
    double nonPert = NonPert(sB,Q,x1,x2);
    if(iNptCut == 1) return 0;

    double sud = Sudakov(sB,Q);
    double cfcf = CxfCxf(sB,x1,x2);

    return z*BesJ0(z)*sud*cfcf*nonPert;
}

double Process::NonPert(double b, double Q, double xa, double xb){
    double b2 = b*b;
    double exponent;
    double bStar=b/(sqrt(1+pow(b/bMax,2)));
    double x_0 = 0.01;
    double lambda=0.2;
    switch(iNonPert){
        case 1:
            exponent=b2*(g[0]+g[1]*log(Q/2.0/Q0));
            break;
        case 2:
            exponent=g[1]*4.0*AVec[0]*log(C2*Q*bMax/C1)*log(b/bStar);
            break;
        case 3:
            exponent=b*(g[0]*(b+g[2]*log(100*xa*xb)+g[1]*b*log(Q/2.0/Q0)));
            break;
        case 4:
            exponent=b2*(g[0]+g[2]*log(100*xa*xb)+g[1]*log(Q/2.0/Q0));
            break;
        case 5:
            exponent=b2*(g[0]*(1+g[2]*log(100*xa*xb))+g[1]*log(Q/2.0/Q0));
            break;
        case 6:
            exponent=g[0]*b2+g[1]*log(b/bStar)*log(Q/Q0)+g[2]*b2*(pow(x_0/xa,lambda)+pow(x_0/xb,lambda));
            break;
        case 7:
            exponent=b2*g[0];
            break;
    }

//    if(exponent>nptCut) {
    if(exponent>20.0) {
        iNptCut = 1;
        return 0;
    }
    
    iNptCut = 0;
    return exp(-exponent);
}

double Process::Sudakov(double b, double Q) {
    double bStar=b/(sqrt(1+pow(b/bMax,2)));

    C2 = 1;
    C1 = 1.123;

    double upLim = 2*log(C2*Q);
    double dnLim = 2*log(C1/bStar);

    auto boundSudInt = std::function<double(double)>(std::bind(&Process::SudInt,this,std::placeholders::_1,Q));
    Integrate sudInt(boundSudInt);
    if(upLim > dnLim) {
        return exp(-sudInt.Adzint(dnLim, upLim,1E-16,1E-4,2,2));
    } else {
        return exp(sudInt.Adzint(dnLim, upLim,1E-16,1E-4,2,2));
    }
}

double Process::SudInt(double dlmu2, double Q){
    double amu = sqrt(exp(dlmu2));
    double sAlpi = pdf -> Alpi(amu);
    int nfEff = pdf -> NFL(amu);

    std::map<std::string, double> coef = ABSetup(PType, nfEff);

    C2 = 1;
    C1 = 1.123;

    double sQ = C2*Q;
    double sudInt = 0;
    double dlQ = log(sQ*sQ)-dlmu2;
    std::vector<double> AVec(A), BVec(B);
    if(A >= 1) AVec[0] = coef["A1"];
    if(A >= 2) AVec[1] = coef["A2"];
    if(A >= 3) AVec[2] = coef["A3"];
    if(B >= 1) BVec[0] = coef["B1"];
    if(B >= 2) BVec[1] = coef["B2"];
    for(int i=0; i<AVec.size(); i++){
        sudInt += pow(sAlpi,i+1)*dlQ*AVec[i];
    }
    for(int i=0; i<BVec.size(); i++){
        sudInt += pow(sAlpi,i+1)*BVec[i];
    }

    return sudInt;
}

double Process::ResumAsy(double b, double x1, double x2, double s, double qt) {
    double dbe=1.0/(b*qt*qt);
    double fic0 = FIC(b,x1,x2,s,qt);
    double fic1 = (FIC(b+dbe/2.0,x1,x2,s,qt)-FIC(b-dbe/2.0,x1,x2,s,qt))/dbe;
    double fic2 = (FIC(b+dbe/2.0,x1,x2,s,qt)-2.0*FIC(b,x1,x2,s,qt)+FIC(b-dbe,x1,x2,s,qt))/dbe/dbe;
    double fis0 = FIS(b,x1,x2,s,qt);
    double fis1 = (FIS(b+dbe/2.0,x1,x2,s,qt)-FIS(b-dbe/2.0,x1,x2,s,qt))/dbe;
    double fis2 = (FIS(b+dbe/2.0,x1,x2,s,qt)-2.0*FIS(b,x1,x2,s,qt)+FIS(b-dbe,x1,x2,s,qt))/dbe/dbe;
    double t1 = b*qt-M_PI/4.0;
    double t2 = cos(t1);
    double t3 = sin(t1);
    double t4 = 1.0/qt;
    double yic = t2*(-t4*t4*fic1)+t3*(-t4*fic0+t4*t4*t4*fic2);
    double yis = t3*(-t4*t4*fis1)+t2*(t4*fis0-t4*t4*t4*fis2);

    return 0.5*(yic-yis);
}

std::vector<double> Process::FICIS(double b,double x1, double x2, double s, double qt) {
    std::vector<double> results;
    results.resize(3);

    results[0] = 1.0/(b*qt);
    results[1] = sqrt(2*b/M_PI/qt);
    results[2] = NonPert(b,sqrt(s),x1,x2)*Sudakov(b,sqrt(s))*CxfCxf(b,x1,x2);
    return results;
}

double Process::FIC(double b,double x1, double x2,double s, double qt) {
    std::vector<double> results = FICIS(b,x1,x2,s,qt);
    double t3=p00+p02*results[0]*results[0]+p04*pow(results[0],4);
    return results[1]*t3*results[2];
}

double Process::FIS(double b,double x1, double x2,double s, double qt) {
    std::vector<double> results = FICIS(b,x1,x2,s,qt);
    double t3=q01*results[0]+q03*pow(results[0],3);
    return results[1]*t3*results[2];
}

double Process::CxfCxf(double b, double x1, double x2) {
    double bs=bStar(b);
    double mu=C1/bs;
    int nfEff = pdf -> NFL(mu);

    std::map<int,double> convPart1, convPart2;
    for(int i = 1; i < 6; i++) {
        convPart1[i] = Conv(PType,i,x1,mu,nfEff);
        convPart1[-i] = Conv(PType,-i,x1,mu,nfEff);
        convPart2[i] = Conv(PType,i,x2,mu,nfEff);
        convPart2[-i] = Conv(PType,-i,x2,mu,nfEff);
    }

    double u_db=0, db_u=0;
    u_db = convPart1[1]*convPart2[-1]+convPart1[3]*convPart2[-3]+convPart1[5]*convPart2[-5];
    db_u = convPart2[1]*convPart1[-1]+convPart2[3]*convPart1[-3]+convPart2[5]*convPart1[-5];

    return u_db+db_u;
}
