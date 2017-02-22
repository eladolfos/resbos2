#include "../Process.hh"

// Calculate matrix element for W boson
double Wpm::ME(double *args, double *wgts) {
    // This section is for testing purposes only
    double cw2 = mw2/(mz*mz);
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

    double fEven = (fL*fL + fR*fR) *
            ((1.0 + pow(cos(theSta),2)) *      (SigS + SigY[0]) + // L0
            (1.0 - 3.0*pow(cos(theSta),2))/2.0 *      SigY[2]  + // A0
            sin(2.0*theSta)*cos(phiSta) *             SigY[1]  + // A1
            pow(sin(theSta),2)*cos(2.0*phiSta)/2.0 *  SigY[2] ); // A2
    double fOdd = (fL*fL - fR*fR) *
            (2.0*cos(theSta) *                 (SigA + SigY[3]) + // A3
            sin(theSta)*cos(phiSta) *                 SigY[4]);  // A4

    return 4*pow(Q,4)*(fEven+sign*fOdd)/Prop;
}

// Calculate asymptotic piece for W+ bosons
std::vector<double> Wp::GetAsym(double x1, double x2, double amu, double Qt){
    std::map<int,double> splitSud1, splitSud2;
    std::map<int,double> apdf1, apdf2;

    apdf2[-1] = pdf -> Apdf(-1,x2,amu);
    apdf2[-3] = pdf -> Apdf(-3,x2,amu);
    apdf2[-5] = pdf -> Apdf(-5,x2,amu);
    splitSud1[2] = SplitSud(2,x1,amu,Qt);
    splitSud1[4] = SplitSud(4,x1,amu,Qt);

    apdf1[-1] = pdf -> Apdf(-1,x1,amu);
    apdf1[-3] = pdf -> Apdf(-3,x1,amu);
    apdf1[-5] = pdf -> Apdf(-5,x1,amu);
    splitSud2[2] = SplitSud(2,x2,amu,Qt);
    splitSud2[4] = SplitSud(4,x2,amu,Qt);

    apdf1[2] = pdf -> Apdf(2,x1,amu);
    apdf1[4] = pdf -> Apdf(4,x1,amu);
    splitSud2[-1] = SplitSud(-1,x2,amu,Qt);
    splitSud2[-3] = SplitSud(-3,x2,amu,Qt);
    splitSud2[-5] = SplitSud(-5,x2,amu,Qt);

    apdf2[2] = pdf -> Apdf(2,x2,amu);
    apdf2[4] = pdf -> Apdf(4,x2,amu);
    splitSud1[-1] = SplitSud(-1,x1,amu,Qt);
    splitSud1[-3] = SplitSud(-3,x1,amu,Qt);
    splitSud1[-5] = SplitSud(-5,x1,amu,Qt);

    double u_db = VKM.GetCKM(0,0)*splitSud1[2]*apdf2[-1]
                + VKM.GetCKM(0,1)*splitSud1[2]*apdf2[-3]
                + VKM.GetCKM(0,2)*splitSud1[2]*apdf2[-5]
                + VKM.GetCKM(1,0)*splitSud1[4]*apdf2[-1]
                + VKM.GetCKM(1,1)*splitSud1[4]*apdf2[-3]
                + VKM.GetCKM(1,2)*splitSud1[4]*apdf2[-5];

    double db_u = VKM.GetCKM(0,0)*splitSud2[2]*apdf1[-1]
                + VKM.GetCKM(0,1)*splitSud2[2]*apdf1[-3]
                + VKM.GetCKM(0,2)*splitSud2[2]*apdf1[-5]
                + VKM.GetCKM(1,0)*splitSud2[4]*apdf1[-1]
                + VKM.GetCKM(1,1)*splitSud2[4]*apdf1[-3]
                + VKM.GetCKM(1,2)*splitSud2[4]*apdf1[-5];
        
    double u_db_2 = VKM.GetCKM(0,0)*apdf1[2]*splitSud2[-1]
                  + VKM.GetCKM(0,1)*apdf1[2]*splitSud2[-3]
                  + VKM.GetCKM(0,2)*apdf1[2]*splitSud2[-5]
                  + VKM.GetCKM(1,0)*apdf1[4]*splitSud2[-1]
                  + VKM.GetCKM(1,1)*apdf1[4]*splitSud2[-3]
                  + VKM.GetCKM(1,2)*apdf1[4]*splitSud2[-5];

    double db_u_2 = VKM.GetCKM(0,0)*apdf2[2]*splitSud1[-1]
                  + VKM.GetCKM(0,1)*apdf2[2]*splitSud1[-3]
                  + VKM.GetCKM(0,2)*apdf2[2]*splitSud1[-5]
                  + VKM.GetCKM(1,0)*apdf2[4]*splitSud1[-1]
                  + VKM.GetCKM(1,1)*apdf2[4]*splitSud1[-3]
                  + VKM.GetCKM(1,2)*apdf2[4]*splitSud1[-5];

    double asym_1 = u_db+u_db_2+db_u+db_u_2;
    double asym_2 = u_db+u_db_2-db_u-db_u_2;

    double g_u = SplitSud(0,x1,amu,Qt)*(
                 apdf2[2]*(VKM.GetCKM(0,0)+VKM.GetCKM(0,1)+VKM.GetCKM(0,2))
               + apdf2[4]*(VKM.GetCKM(1,0)+VKM.GetCKM(1,1)+VKM.GetCKM(1,2)) );

    double u_g = SplitSud(0,x2,amu,Qt)*(
                 apdf1[2]*(VKM.GetCKM(0,0)+VKM.GetCKM(0,1)+VKM.GetCKM(0,2))
               + apdf1[4]*(VKM.GetCKM(1,0)+VKM.GetCKM(1,1)+VKM.GetCKM(1,2)) );

    double g_db = SplitSud(0,x1,amu,Qt)*(
                  apdf2[-1]*(VKM.GetCKM(0,0)+VKM.GetCKM(1,0))
                + apdf2[-3]*(VKM.GetCKM(0,1)+VKM.GetCKM(1,1))
                + apdf2[-5]*(VKM.GetCKM(0,2)+VKM.GetCKM(1,2)) );

    double db_g = SplitSud(0,x2,amu,Qt)*(
                  apdf1[-1]*(VKM.GetCKM(0,0)+VKM.GetCKM(1,0))
                + apdf1[-3]*(VKM.GetCKM(0,1)+VKM.GetCKM(1,1))
                + apdf1[-5]*(VKM.GetCKM(0,2)+VKM.GetCKM(1,2)) );
                 

    double asym_3 = g_db + db_g + u_g + g_u;
    double asym_4 = g_db - db_g + u_g - g_u;

    std::vector<double> asym(2);
    asym[0] = asym_1+asym_3;
    asym[1] = asym_2+asym_4;

    return asym;
}

// Calculate convolution piece for W+ bosons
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
                + VKM.GetCKM(1,0)*convPart1[4]*convPart2[-1]
                + VKM.GetCKM(1,1)*convPart1[4]*convPart2[-3]
                + VKM.GetCKM(1,2)*convPart1[4]*convPart2[-5];

    convPart2[2] = SearchCxFMap(2,x2,mu,nfEff);
    convPart2[4] = SearchCxFMap(4,x2,mu,nfEff);
    convPart1[-1] = SearchCxFMap(-1,x1,mu,nfEff);
    convPart1[-3] = SearchCxFMap(-3,x1,mu,nfEff);
    convPart1[-5] = SearchCxFMap(-5,x1,mu,nfEff);

    double db_u = VKM.GetCKM(0,0)*convPart2[2]*convPart1[-1]
                + VKM.GetCKM(0,1)*convPart2[2]*convPart1[-3]
                + VKM.GetCKM(0,2)*convPart2[2]*convPart1[-5]
                + VKM.GetCKM(1,0)*convPart2[4]*convPart1[-1]
                + VKM.GetCKM(1,1)*convPart2[4]*convPart1[-3]
                + VKM.GetCKM(1,2)*convPart2[4]*convPart1[-5];

    if(mode == 0) return u_db+db_u;
    else return u_db-db_u;
}

// Calculate perturbative piece for W+ bosons
std::vector<double> Wp::PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {
    std::vector<double> pLumi(5);
    std::map<int,double> apdf1, apdf2;
    apdf1[2] = pdf -> Apdf(2,x1,amu);
    apdf1[4] = pdf -> Apdf(4,x1,amu);
    apdf2[-1] = pdf -> Apdf(-1,x2,amu);
    apdf2[-3] = pdf -> Apdf(-3,x2,amu);
    apdf2[-5] = pdf -> Apdf(-5,x2,amu);
    apdf2[2] = pdf -> Apdf(2,x2,amu);
    apdf2[4] = pdf -> Apdf(4,x2,amu);
    apdf1[-1] = pdf -> Apdf(-1,x1,amu);
    apdf1[-3] = pdf -> Apdf(-3,x1,amu);
    apdf1[-5] = pdf -> Apdf(-5,x1,amu);

    double u_db = VKM.GetCKM(0,0)*apdf1[2]*apdf2[-1] 
                + VKM.GetCKM(0,1)*apdf1[2]*apdf2[-3] 
                + VKM.GetCKM(0,2)*apdf1[2]*apdf2[-5] 
                + VKM.GetCKM(1,0)*apdf1[4]*apdf2[-1] 
                + VKM.GetCKM(1,1)*apdf1[4]*apdf2[-3] 
                + VKM.GetCKM(1,2)*apdf1[4]*apdf2[-5];

    double db_u = VKM.GetCKM(0,0)*apdf2[2]*apdf1[-1] 
                + VKM.GetCKM(0,1)*apdf2[2]*apdf1[-3] 
                + VKM.GetCKM(0,2)*apdf2[2]*apdf1[-5] 
                + VKM.GetCKM(1,0)*apdf2[4]*apdf1[-1] 
                + VKM.GetCKM(1,1)*apdf2[4]*apdf1[-3] 
                + VKM.GetCKM(1,2)*apdf2[4]*apdf1[-5];

    std::vector<double> amp1QQ = Amp2QQ(sh,th,uh,Q,Qt), amp2QQ = Amp2QQ(sh,uh,th,Q,Qt);
    pLumi[0] = 1.0/sh*(u_db*amp1QQ[0]+db_u*amp2QQ[0]);
    pLumi[1] = 1.0/sh*(u_db*amp1QQ[1]-db_u*amp2QQ[1]);
    pLumi[2] = 1.0/sh*(u_db*amp1QQ[2]+db_u*amp2QQ[2]);
    pLumi[3] = 1.0/sh*(u_db*amp1QQ[3]-db_u*amp2QQ[3]);
    pLumi[4] = 1.0/sh*(u_db*amp1QQ[4]+db_u*amp2QQ[4]);


    return pLumi;
}

// Calculate perturbative piece for W+ bosons
std::vector<double> Wp::PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {
    std::vector<double> pLumi(5);

    double g_u = pdf -> Apdf(0,x1,amu)*(
                 pdf -> Apdf(2,x2,amu)*(VKM.GetCKM(0,0)+VKM.GetCKM(0,1)+VKM.GetCKM(0,2))
               + pdf -> Apdf(4,x2,amu)*(VKM.GetCKM(1,0)+VKM.GetCKM(1,1)+VKM.GetCKM(1,2)) );

    double u_g = pdf -> Apdf(0,x2,amu)*(
                 pdf -> Apdf(2,x1,amu)*(VKM.GetCKM(0,0)+VKM.GetCKM(0,1)+VKM.GetCKM(0,2))
               + pdf -> Apdf(4,x1,amu)*(VKM.GetCKM(1,0)+VKM.GetCKM(1,1)+VKM.GetCKM(1,2)) );

    double g_db = pdf -> Apdf(0,x1,amu)*(
                  pdf -> Apdf(-1,x2,amu)*(VKM.GetCKM(0,0)+VKM.GetCKM(1,0))
                + pdf -> Apdf(-3,x2,amu)*(VKM.GetCKM(0,1)+VKM.GetCKM(1,1))
                + pdf -> Apdf(-5,x2,amu)*(VKM.GetCKM(0,2)+VKM.GetCKM(1,2)) );

    double db_g = pdf -> Apdf(0,x2,amu)*(
                  pdf -> Apdf(-1,x1,amu)*(VKM.GetCKM(0,0)+VKM.GetCKM(1,0))
                + pdf -> Apdf(-3,x1,amu)*(VKM.GetCKM(0,1)+VKM.GetCKM(1,1))
                + pdf -> Apdf(-5,x1,amu)*(VKM.GetCKM(0,2)+VKM.GetCKM(1,2)) );

    std::vector<double> ampGQ = Amp2GQ(sh,th,uh,Q,Qt), ampQG = Amp2GQ(sh,uh,th,Q,Qt);
    pLumi[0] = 1.0/sh*((g_u+g_db)*ampGQ[0]+(u_g+db_g)*ampQG[0]);
    pLumi[1] = 1.0/sh*((g_u+g_db)*ampGQ[1]-(u_g+db_g)*ampQG[1]);
    pLumi[2] = 1.0/sh*((g_u+g_db)*ampGQ[2]+(u_g+db_g)*ampQG[2]);
    pLumi[3] = 1.0/sh*((-g_u+g_db)*ampGQ[3]+ (u_g-db_g)*ampQG[3]);
    pLumi[4] = 1.0/sh*((-g_u+g_db)*ampGQ[4]+(-u_g+db_g)*ampQG[4]);

    return pLumi;


}

// Calculate asymptotic piece for W- bosons
std::vector<double> Wm::GetAsym(double x1, double x2, double amu, double Qt){
    std::map<int,double> splitSud1, splitSud2;
    std::map<int,double> apdf1, apdf2;

    apdf2[1] = pdf -> Apdf(1,x2,amu);
    apdf2[3] = pdf -> Apdf(3,x2,amu);
    apdf2[5] = pdf -> Apdf(5,x2,amu);
    splitSud1[-2] = SplitSud(-2,x1,amu,Qt);
    splitSud1[-4] = SplitSud(-4,x1,amu,Qt);

    apdf1[1] = pdf -> Apdf(1,x1,amu);
    apdf1[3] = pdf -> Apdf(3,x1,amu);
    apdf1[5] = pdf -> Apdf(5,x1,amu);
    splitSud2[-2] = SplitSud(-2,x2,amu,Qt);
    splitSud2[-4] = SplitSud(-4,x2,amu,Qt);

    apdf1[-2] = pdf -> Apdf(-2,x1,amu);
    apdf1[-4] = pdf -> Apdf(-4,x1,amu);
    splitSud2[1] = SplitSud(1,x2,amu,Qt);
    splitSud2[3] = SplitSud(3,x2,amu,Qt);
    splitSud2[5] = SplitSud(5,x2,amu,Qt);

    apdf2[-2] = pdf -> Apdf(-2,x2,amu);
    apdf2[-4] = pdf -> Apdf(-4,x2,amu);
    splitSud1[1] = SplitSud(1,x1,amu,Qt);
    splitSud1[3] = SplitSud(3,x1,amu,Qt);
    splitSud1[5] = SplitSud(5,x1,amu,Qt);

    double d_ub = VKM.GetCKM(0,0)*splitSud2[-2]*apdf1[1]
                + VKM.GetCKM(0,1)*splitSud2[-2]*apdf1[3]
                + VKM.GetCKM(0,2)*splitSud2[-2]*apdf1[5]
                + VKM.GetCKM(1,0)*splitSud2[-4]*apdf1[1]
                + VKM.GetCKM(1,1)*splitSud2[-4]*apdf1[3]
                + VKM.GetCKM(1,2)*splitSud2[-4]*apdf1[5];

    double ub_d = VKM.GetCKM(0,0)*splitSud1[-2]*apdf2[1]
                + VKM.GetCKM(0,1)*splitSud1[-2]*apdf2[3]
                + VKM.GetCKM(0,2)*splitSud1[-2]*apdf2[5]
                + VKM.GetCKM(1,0)*splitSud1[-4]*apdf2[1]
                + VKM.GetCKM(1,1)*splitSud1[-4]*apdf2[3]
                + VKM.GetCKM(1,2)*splitSud1[-4]*apdf2[5];
        
    double d_ub_2 = VKM.GetCKM(0,0)*apdf2[-2]*splitSud1[1]
                  + VKM.GetCKM(0,1)*apdf2[-2]*splitSud1[3]
                  + VKM.GetCKM(0,2)*apdf2[-2]*splitSud1[5]
                  + VKM.GetCKM(1,0)*apdf2[-4]*splitSud1[1]
                  + VKM.GetCKM(1,1)*apdf2[-4]*splitSud1[3]
                  + VKM.GetCKM(1,2)*apdf2[-4]*splitSud1[5];

    double ub_d_2 = VKM.GetCKM(0,0)*apdf1[-2]*splitSud2[1]
                  + VKM.GetCKM(0,1)*apdf1[-2]*splitSud2[3]
                  + VKM.GetCKM(0,2)*apdf1[-2]*splitSud2[5]
                  + VKM.GetCKM(1,0)*apdf1[-4]*splitSud2[1]
                  + VKM.GetCKM(1,1)*apdf1[-4]*splitSud2[3]
                  + VKM.GetCKM(1,2)*apdf1[-4]*splitSud2[5];

    double asym_1 = d_ub+d_ub_2+ub_d+ub_d_2;
    double asym_2 = d_ub+d_ub_2-ub_d-ub_d_2;

    double g_ub = SplitSud(0,x1,amu,Qt)*(
                 apdf2[-2]*(VKM.GetCKM(0,0)+VKM.GetCKM(0,1)+VKM.GetCKM(0,2))
               + apdf2[-4]*(VKM.GetCKM(1,0)+VKM.GetCKM(1,1)+VKM.GetCKM(1,2)) );

    double ub_g = SplitSud(0,x2,amu,Qt)*(
                 apdf1[-2]*(VKM.GetCKM(0,0)+VKM.GetCKM(0,1)+VKM.GetCKM(0,2))
               + apdf1[-4]*(VKM.GetCKM(1,0)+VKM.GetCKM(1,1)+VKM.GetCKM(1,2)) );

    double g_d = SplitSud(0,x1,amu,Qt)*(
                  apdf2[1]*(VKM.GetCKM(0,0)+VKM.GetCKM(1,0))
                + apdf2[3]*(VKM.GetCKM(0,1)+VKM.GetCKM(1,1))
                + apdf2[5]*(VKM.GetCKM(0,2)+VKM.GetCKM(1,2)) );

    double d_g = SplitSud(0,x2,amu,Qt)*(
                  apdf1[1]*(VKM.GetCKM(0,0)+VKM.GetCKM(1,0))
                + apdf1[3]*(VKM.GetCKM(0,1)+VKM.GetCKM(1,1))
                + apdf1[5]*(VKM.GetCKM(0,2)+VKM.GetCKM(1,2)) );
                 

    double asym_3 = g_ub + ub_g + d_g + g_d;
    double asym_4 = g_ub - ub_g + d_g - g_d;

    std::vector<double> asym(2);
    asym[0] = asym_1+asym_3;
    asym[1] = asym_2+asym_4;

    return asym;
}

// Calculate convolution piece for W- bosons
double Wm::CxfCxf(double b, double x1, double x2, int mode) {
    mB = 80.34; gamB = 2.5;
    double gmu = 1.16637E-5;
    double wcoupl = sqrt(2.0)*mB*mB*gmu/2.0;
    coupl = M_PI*wcoupl*2.0/3.0;
    double bs=bStar(b);
    double mu=C1/bs;
    int nfEff = pdf -> NFL(mu);

    std::map<int,double> convPart1, convPart2;
    convPart1[-2] = SearchCxFMap(-2,x1,mu,nfEff);
    convPart1[-4] = SearchCxFMap(-4,x1,mu,nfEff);
    convPart2[1] = SearchCxFMap(1,x2,mu,nfEff);
    convPart2[3] = SearchCxFMap(3,x2,mu,nfEff);
    convPart2[5] = SearchCxFMap(5,x2,mu,nfEff);

    double ub_d = VKM.GetCKM(0,0)*convPart1[-2]*convPart2[1]
                + VKM.GetCKM(0,1)*convPart1[-2]*convPart2[3]
                + VKM.GetCKM(0,2)*convPart1[-2]*convPart2[5]
                + VKM.GetCKM(1,0)*convPart1[-4]*convPart2[1]
                + VKM.GetCKM(1,1)*convPart1[-4]*convPart2[3]
                + VKM.GetCKM(1,2)*convPart1[-4]*convPart2[5];

    convPart2[-2] = SearchCxFMap(-2,x2,mu,nfEff);
    convPart2[-4] = SearchCxFMap(-4,x2,mu,nfEff);
    convPart1[1] = SearchCxFMap(1,x1,mu,nfEff);
    convPart1[3] = SearchCxFMap(3,x1,mu,nfEff);
    convPart1[5] = SearchCxFMap(5,x1,mu,nfEff);

    double d_ub = VKM.GetCKM(0,0)*convPart2[-2]*convPart1[1]
                + VKM.GetCKM(0,1)*convPart2[-2]*convPart1[3]
                + VKM.GetCKM(0,2)*convPart2[-2]*convPart1[5]
                + VKM.GetCKM(1,0)*convPart2[-4]*convPart1[1]
                + VKM.GetCKM(1,1)*convPart2[-4]*convPart1[3]
                + VKM.GetCKM(1,2)*convPart2[-4]*convPart1[5];

    if(mode == 0) return d_ub+ub_d;
    else return d_ub-ub_d;
}

// Calculate perturbative piece for W- bosons
std::vector<double> Wm::PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {
    std::vector<double> pLumi(5);
    std::map<int,double> apdf1, apdf2;
    apdf1[-2] = pdf -> Apdf(-2,x1,amu);
    apdf1[-4] = pdf -> Apdf(-4,x1,amu);
    apdf2[1] = pdf -> Apdf(1,x2,amu);
    apdf2[3] = pdf -> Apdf(3,x2,amu);
    apdf2[5] = pdf -> Apdf(5,x2,amu);
    apdf2[-2] = pdf -> Apdf(-2,x2,amu);
    apdf2[-4] = pdf -> Apdf(-4,x2,amu);
    apdf1[1] = pdf -> Apdf(1,x1,amu);
    apdf1[3] = pdf -> Apdf(3,x1,amu);
    apdf1[5] = pdf -> Apdf(5,x1,amu);

    double ub_d = VKM.GetCKM(0,0)*apdf1[-2]*apdf2[1] 
                + VKM.GetCKM(0,1)*apdf1[-2]*apdf2[3] 
                + VKM.GetCKM(0,2)*apdf1[-2]*apdf2[5] 
                + VKM.GetCKM(1,0)*apdf1[-4]*apdf2[1] 
                + VKM.GetCKM(1,1)*apdf1[-4]*apdf2[3] 
                + VKM.GetCKM(1,2)*apdf1[-4]*apdf2[5];

    double d_ub = VKM.GetCKM(0,0)*apdf2[-2]*apdf1[1] 
                + VKM.GetCKM(0,1)*apdf2[-2]*apdf1[3] 
                + VKM.GetCKM(0,2)*apdf2[-2]*apdf1[5] 
                + VKM.GetCKM(1,0)*apdf2[-4]*apdf1[1] 
                + VKM.GetCKM(1,1)*apdf2[-4]*apdf1[3] 
                + VKM.GetCKM(1,2)*apdf2[-4]*apdf1[5];

    std::vector<double> amp1QQ = Amp2QQ(sh,th,uh,Q,Qt), amp2QQ = Amp2QQ(sh,uh,th,Q,Qt);
    pLumi[0] = 1.0/sh*(d_ub*amp1QQ[0]+ub_d*amp2QQ[0]);
    pLumi[1] = 1.0/sh*(d_ub*amp1QQ[1]-ub_d*amp2QQ[1]);
    pLumi[2] = 1.0/sh*(d_ub*amp1QQ[2]+ub_d*amp2QQ[2]);
    pLumi[3] = 1.0/sh*(d_ub*amp1QQ[3]-ub_d*amp2QQ[3]);
    pLumi[4] = 1.0/sh*(d_ub*amp1QQ[4]+ub_d*amp2QQ[4]);


    return pLumi;
}

// Calculate perturbative piece for W- bosons
std::vector<double> Wm::PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {
    std::vector<double> pLumi(5);

    double g_ub = pdf -> Apdf(0,x1,amu)*(
                  pdf -> Apdf(-2,x2,amu)*(VKM.GetCKM(0,0)+VKM.GetCKM(0,1)+VKM.GetCKM(0,2))
                + pdf -> Apdf(-4,x2,amu)*(VKM.GetCKM(1,0)+VKM.GetCKM(1,1)+VKM.GetCKM(1,2)) );

    double ub_g = pdf -> Apdf(0,x2,amu)*(
                  pdf -> Apdf(-2,x1,amu)*(VKM.GetCKM(0,0)+VKM.GetCKM(0,1)+VKM.GetCKM(0,2))
                + pdf -> Apdf(-4,x1,amu)*(VKM.GetCKM(1,0)+VKM.GetCKM(1,1)+VKM.GetCKM(1,2)) );

    double g_d = pdf -> Apdf(0,x1,amu)*(
                 pdf -> Apdf(1,x2,amu)*(VKM.GetCKM(0,0)+VKM.GetCKM(1,0))
               + pdf -> Apdf(3,x2,amu)*(VKM.GetCKM(0,1)+VKM.GetCKM(1,1))
               + pdf -> Apdf(5,x2,amu)*(VKM.GetCKM(0,2)+VKM.GetCKM(1,2)) );

    double d_g = pdf -> Apdf(0,x2,amu)*(
                 pdf -> Apdf(1,x1,amu)*(VKM.GetCKM(0,0)+VKM.GetCKM(1,0))
               + pdf -> Apdf(3,x1,amu)*(VKM.GetCKM(0,1)+VKM.GetCKM(1,1))
               + pdf -> Apdf(5,x1,amu)*(VKM.GetCKM(0,2)+VKM.GetCKM(1,2)) );

    std::vector<double> ampGQ = Amp2GQ(sh,th,uh,Q,Qt), ampQG = Amp2GQ(sh,uh,th,Q,Qt);
    pLumi[0] = 1.0/sh*((g_d+g_ub)*ampGQ[0]+(d_g+ub_g)*ampQG[0]);
    pLumi[1] = 1.0/sh*((g_d+g_ub)*ampGQ[1]-(d_g+ub_g)*ampQG[1]);
    pLumi[2] = 1.0/sh*((g_d+g_ub)*ampGQ[2]+(d_g+ub_g)*ampQG[2]);
    pLumi[3] = 1.0/sh*((-g_d+g_ub)*ampGQ[3]+ (d_g-ub_g)*ampQG[3]);
    pLumi[4] = 1.0/sh*((-g_d+g_ub)*ampGQ[4]+(-d_g+ub_g)*ampQG[4]);

    return pLumi;


}
