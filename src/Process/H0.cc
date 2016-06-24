#include "../Process.hh"

double H0::METest() {
    return H(125,172);
}

// Currently only for the infinite mass limit
double H0::Ch(const double mQ) {
    return 11.0/2.0;
}

double H0::H(const double mu, const double mQ) {
    int nf = pdf -> NFL(mu);
    if(HOrder==0) return 1;
    else if(HOrder==1) return 1+pdf->Alpi(mu)*H1(mQ);
    else if(HOrder==2) return 1+pdf->Alpi(mu)*(H1(mQ)+pdf->Alpi(mu)*H2(nf,mQ));
    else throw std::runtime_error("Invalid HOrder value");
}

double H0::H1(const double mQ) {
    return CA*M_PI*M_PI/2.0+Ch(mQ);
}

double H0::H2(const int nf, const double mQ) {
    double Lq = log(pow(mh/mQ,2));
    return CA*CA*(3187.0/288.0+7.0/8.0*Lq+157.0/72.0*M_PI*M_PI+13.0/144.0*pow(M_PI,4)-55.0/18.0*ZETA3)
         + CA*CF*(-145.0/24.0-11.0/8.0*Lq-3.0/4.0*M_PI*M_PI)+9.0/4.0*CF*CF-5.0/96.0*CA
         - CA*nf*(287.0/144.0+5.0/36.0*M_PI*M_PI+4.0/9.0*ZETA3)
         + CF*nf*(-41.0/24.0+0.5*Lq+ZETA3);
}

double H0::ME(double *args, double *wgts) {
    // This section is for testing purposes only
    
    //Match variables to that in the original ResBos code for convience of checking
    double Q = args[0], theSta = args[1], phiSta = args[2];
    double SigS = wgts[0], SigA = wgts[1], SigY[5];
    for(int i = 0; i < 5; i++){
        SigY[i] = wgts[i+2];
    }

}

std::vector<double> H0::GetAsym(double x1, double x2, double amu, double Qt){
    std::map<int,double> splitSud1, splitSud2;
    std::map<int,double> apdf1, apdf2;
    for(int i = 0; i < 6; i++) {
        apdf1[i] = pdf -> Apdf(i,x1,amu);
        if(i!=0) apdf1[-i] = pdf -> Apdf(-i,x1,amu);
        apdf2[i] = pdf -> Apdf(i,x2,amu);
        if(i!=0) apdf2[-i] = pdf -> Apdf(-i,x2,amu);

        splitSud1[i] = SplitSud(i,x1,amu,Qt);
        if(i!=0) splitSud1[-i] = SplitSud(-i,x1,amu,Qt);
        splitSud2[i] = SplitSud(i,x2,amu,Qt);
        if(i!=0) splitSud2[-i] = SplitSud(-i,x2,amu,Qt);
    }

    double d_db = splitSud1[1]*apdf2[-1]+splitSud1[3]*apdf2[-3]+splitSud1[5]*apdf2[-5];
    double d_db_2 = splitSud2[-1]*apdf1[1]+splitSud2[-3]*apdf1[3]+splitSud2[-5]*apdf1[5];
    double db_d = splitSud1[-1]*apdf2[1]+splitSud1[-3]*apdf2[3]+splitSud1[-5]*apdf2[5];
    double db_d_2 = splitSud2[1]*apdf1[-1]+splitSud2[3]*apdf1[-3]+splitSud2[5]*apdf1[-5];

    double asym_1 = d_db+d_db_2+db_d+db_d_2;
    double asym_2 = d_db+d_db_2-db_d-db_d_2;

    double g_db = splitSud1[0]*(apdf2[-1]+apdf2[-3]+apdf2[-5]);
    double g_d = splitSud1[0]*(apdf2[1]+apdf2[3]+apdf2[5]);
    double db_g = splitSud2[0]*(apdf1[-1]+apdf1[-3]+apdf1[-5]);
    double d_g = splitSud2[0]*(apdf1[1]+apdf1[3]+apdf1[5]);

    double asym_3 = g_db + g_d + db_g + d_g;
    double asym_4 = g_db - g_d - db_g + d_g;

    std::vector<double> asym(2);
    asym[0] = asym_1+asym_3;
    asym[1] = asym_2+asym_4;

    return asym;
}

double H0::CxfCxf(double b, double x1, double x2, int mode) {
    double bs=bStar(b);
    double mu=C1/bs;
    int nfEff = pdf -> NFL(mu);

    std::map<int,double> convPart1, convPart2;
    for(int i = 1; i < 6; i=i+2) {
        convPart1[i] = SearchCxFMap(i,x1,mu,nfEff);
        convPart1[-i] = SearchCxFMap(-i,x1,mu,nfEff);
        convPart2[i] = SearchCxFMap(i,x2,mu,nfEff);
        convPart2[-i] = SearchCxFMap(-i,x2,mu,nfEff);
    }

    double d_db=0, db_d=0;
    d_db = convPart1[1]*convPart2[-1]+convPart1[3]*convPart2[-3]+convPart1[5]*convPart2[-5];
    db_d = convPart2[1]*convPart1[-1]+convPart2[3]*convPart1[-3]+convPart2[5]*convPart1[-5];

    if(mode == 0) return d_db+db_d;
    else return d_db-db_d;
}

std::vector<double> H0::PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {
    std::vector<double> pLumi(5);

    double d_db=0;
    double db_d=0; 

    if(beam == -1) {
        d_db = pdf->Apdf(1,x1,amu)*pdf->Apdf(1,x2,amu)+pdf->Apdf(3,x1,amu)*pdf->Apdf(3,x2,amu)+pdf->Apdf(5,x1,amu)*pdf->Apdf(5,x2,amu);
        db_d = pdf->Apdf(-1,x1,amu)*pdf->Apdf(-1,x2,amu)+pdf->Apdf(-3,x1,amu)*pdf->Apdf(-3,x2,amu)+pdf->Apdf(-5,x1,amu)*pdf->Apdf(-5,x2,amu);
    } else if(beam == 1) {
        d_db = pdf->Apdf(1,x1,amu)*pdf->Apdf(-1,x2,amu)+pdf->Apdf(3,x1,amu)*pdf->Apdf(-3,x2,amu)+pdf->Apdf(5,x1,amu)*pdf->Apdf(-5,x2,amu);
        db_d = pdf->Apdf(-1,x1,amu)*pdf->Apdf(1,x2,amu)+pdf->Apdf(-3,x1,amu)*pdf->Apdf(3,x2,amu)+pdf->Apdf(-5,x1,amu)*pdf->Apdf(5,x2,amu);
    }

    std::vector<double> amp1QQ = Amp2QQ(sh,th,uh,Q,Qt), amp2QQ = Amp2QQ(sh,uh,th,Q,Qt);
    pLumi[0] = 1.0/sh*(d_db*amp1QQ[0]+db_d*amp2QQ[0]);
    pLumi[1] = 1.0/sh*(d_db*amp1QQ[1]-db_d*amp2QQ[1]);
    pLumi[2] = 1.0/sh*(d_db*amp1QQ[2]+db_d*amp2QQ[2]);
    pLumi[3] = 1.0/sh*(d_db*amp1QQ[3]-db_d*amp2QQ[3]);
    pLumi[4] = 1.0/sh*(d_db*amp1QQ[4]+db_d*amp2QQ[4]);


    return pLumi;
}

std::vector<double> H0::PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {
    std::vector<double> pLumi(5);

    double g_qb=0, g_q=0, q_g=0, qb_g=0;

    if(beam == -1) {
        g_qb = pdf->Apdf(0,x1,amu)*(pdf->Apdf(1,x2,amu)+pdf->Apdf(3,x2,amu)+pdf->Apdf(5,x2,amu));
        g_q  = pdf->Apdf(0,x1,amu)*(pdf->Apdf(-1,x2,amu)+pdf->Apdf(-3,x2,amu)+pdf->Apdf(-5,x2,amu));
        q_g  = pdf->Apdf(0,x2,amu)*(pdf->Apdf(1,x1,amu)+pdf->Apdf(3,x1,amu)+pdf->Apdf(5,x1,amu));
        qb_g = pdf->Apdf(0,x2,amu)*(pdf->Apdf(-1,x1,amu)+pdf->Apdf(-3,x1,amu)+pdf->Apdf(-5,x1,amu));
    } else if(beam == 1) {
        g_qb = pdf->Apdf(0,x1,amu)*(pdf->Apdf(-1,x2,amu)+pdf->Apdf(-3,x2,amu)+pdf->Apdf(-5,x2,amu));
        g_q  = pdf->Apdf(0,x1,amu)*(pdf->Apdf(1,x2,amu)+pdf->Apdf(3,x2,amu)+pdf->Apdf(5,x2,amu));
        q_g  = pdf->Apdf(0,x2,amu)*(pdf->Apdf(1,x1,amu)+pdf->Apdf(3,x1,amu)+pdf->Apdf(5,x1,amu));
        qb_g = pdf->Apdf(0,x2,amu)*(pdf->Apdf(-1,x1,amu)+pdf->Apdf(-3,x1,amu)+pdf->Apdf(-5,x1,amu));
    }
    std::vector<double> ampGQ = Amp2GQ(sh,th,uh,Q,Qt), ampQG = Amp2GQ(sh,uh,th,Q,Qt);
    pLumi[0] = 1.0/sh*((g_q+g_qb)*ampGQ[0]+(q_g+qb_g)*ampQG[0]);
    pLumi[1] = 1.0/sh*((g_q+g_qb)*ampGQ[1]-(q_g+qb_g)*ampQG[1]);
    pLumi[2] = 1.0/sh*((g_q+g_qb)*ampGQ[2]+(q_g+qb_g)*ampQG[2]);
    pLumi[3] = 1.0/sh*((-g_q+g_qb)*ampGQ[3]+ (q_g-qb_g)*ampQG[3]);
    pLumi[4] = 1.0/sh*((-g_q+g_qb)*ampGQ[4]+(-q_g+qb_g)*ampQG[4]);

    return pLumi;

}
