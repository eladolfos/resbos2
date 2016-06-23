#include "../Process.hh"

double Wpm::ME(double *args, double *wgts) {
    // This section is for testing purposes only
    mB = 80.34; gamB = 2.5;
    ewAlpha = 1.0/137.0;
    double mW2 = pow(80.34,2);
    double gmu = 1.16637E-5;
    double cw2 = mW2/(mB*mB);
    double sw2 = 1.0-cw2;
    double wcoupl = sqrt(2.0)*mB*mB*gmu/2.0;
    double fL = sqrt(wcoupl);
    double fR = 0.0;

    //Match variables to that in the original ResBos code for convience of checking
    double Q = args[0], theSta = args[1], phiSta = args[2];
    double SigS = wgts[0], SigA = wgts[1], SigY[5];
    for(int i = 0; i < 5; i++){
        SigY[i] = wgts[i+2];
    }

    double Prop;
    if(mB == 0) Prop = pow(Q,4);
    else Prop = pow(Q*Q-mB*mB,2)+pow(Q,4)*pow(gamB/mB,2);

    double fEven = ( (fL*fL + fR*fR) *
            (1.0 + pow(cos(theSta),2)) *      (SigS + SigY[0]) + // L0
            (1.0 - 3.0*pow(cos(theSta),2))/2.0 *      SigY[2]  + // A0
            sin(2.0*theSta)*cos(phiSta) *             SigY[1]  + // A1
            pow(sin(theSta),2)*cos(2.0*phiSta)/2.0 *  SigY[2] ); // A2
    double fOdd = ( (fL*fL - fR*fR) *
            2.0*cos(theSta) *                 (SigA + SigY[3]) + // A3
            sin(theSta)*cos(phiSta) *                 SigY[4]);  // A4

    return 4*pow(Q,4)*(fEven+sign*fOdd);
}

std::vector<double> Wp::GetAsym(double x1, double x2, double amu, double Qt){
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

double Wp::CxfCxf(double b, double x1, double x2, int mode) {
    mB = 80.34; gamB = 2.5;
    double gmu = 1.16637E-5;
    double wcoupl = sqrt(2.0)*mB*mB*gmu/2.0;
    coupl = M_PI*wcoupl*2.0/3.0;
    double bs=bStar(b);
    double mu=C1/bs;
    int nfEff = pdf -> NFL(mu);

    std::map<int,double> convPart1, convPart2;
    convPart1[2] = SearchCxFMap(2,x1,mu,nfEff);
    convPart1[4] = SearchCxFMap(4,x1,mu,nfEff);
    convPart2[-1] = SearchCxFMap(-1,x2,mu,nfEff);
    convPart2[-3] = SearchCxFMap(-3,x2,mu,nfEff);
    convPart2[-5] = SearchCxFMap(-5,x2,mu,nfEff);

    double u_db = VKM.GetCKM(0,0)*convPart1[2]*convPart2[-1]
                + VKM.GetCKM(0,1)*convPart1[2]*convPart2[-3]
                + VKM.GetCKM(0,2)*convPart1[2]*convPart2[-5]
                + VKM.GetCKM(1,1)*convPart1[4]*convPart2[-1]
                + VKM.GetCKM(1,2)*convPart1[4]*convPart2[-3]
                + VKM.GetCKM(1,2)*convPart1[4]*convPart2[-5];

    convPart2[2] = SearchCxFMap(2,x2,mu,nfEff);
    convPart2[4] = SearchCxFMap(4,x2,mu,nfEff);
    convPart1[-1] = SearchCxFMap(-1,x1,mu,nfEff);
    convPart1[-3] = SearchCxFMap(-3,x1,mu,nfEff);
    convPart1[-5] = SearchCxFMap(-5,x1,mu,nfEff);

    double db_u = VKM.GetCKM(0,0)*convPart2[2]*convPart1[-1]
                + VKM.GetCKM(0,1)*convPart2[2]*convPart1[-3]
                + VKM.GetCKM(0,2)*convPart2[2]*convPart1[-5]
                + VKM.GetCKM(1,1)*convPart2[4]*convPart1[-1]
                + VKM.GetCKM(1,2)*convPart2[4]*convPart1[-3]
                + VKM.GetCKM(1,2)*convPart2[4]*convPart1[-5];

    if(mode == 0) return u_db+db_u;
    else return u_db-db_u;
}

std::vector<double> Wp::PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {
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

std::vector<double> Wp::PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {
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
