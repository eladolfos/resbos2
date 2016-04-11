#include "../process.h"

double DY::CAA[2], DY::CZZ[2], DY::CZA[2];
std::vector<double> DY::angle(4), DY::CM(3);

void DY::Setup(Settings *s) {
    static double QA[4],EA[2],EZ[2],QZ[4];
    static double sw2Eff[2], facZ, facA;
    double acoupl, zcoupl, cws, sws, sw, cw;
    double XMZ2 = 91.18*91.18;
    double XMW2 = 80.4*80.4;

    // Temporary Mode definition
    mode = 1;

    // Parameter Range
    QMin = s -> ym12Min;
    QMax = s -> ym12Max;
    qtMin = s -> qtMin;
    qtMax = s -> qtMax;

    // Cuts
    pteCut = s -> pteCut;
    yeCut = s -> yeCut;
    delrCut = s -> delrCut;
    ptnCut = s -> ptnCut;
    ynCut = s -> ynCut;
    qtMXY = s -> qTMXY;

    // Hard code cuts for now!!!!!
    ybCut = 6.0;
    yeCut = 10.0;
    pteCut = 1000;
    ptnCut = 0.0;

    // Z Boson Mass
    MBoson = s -> xmwIn;
    GamBoson = s -> gamwIn;
    //if(GamZ < 0) GamZ = GamNLO("Z");

    QMin = 66;
    QMax = 116;
    MBoson = 91.189999999999999;
    GamBoson = 2.4842748929;
    qtMin = 0;
    qtMax = 300;
    qtMXY = 300;
    iY = 0;
    S = 8000;
    iScale = 5;

    //Weak mixing angle
    cws=XMW2/XMZ2;
    sws=1.0-cws;
    sw=sqrt(sws);
    cw=sqrt(cws);

    // Photon couplings
    acoupl = sqrt(2.0)*XMW2*Gmu*2.0*sws;
    facA = sqrt(2.0*acoupl)/2.0;
    QA[0] = (2.0/3.0)*facA; // left up
    QA[1] = (2.0/3.0)*facA; // right up
    QA[2] = (-1.0/3.0)*facA; // left down
    QA[3] = (-1.0/3.0)*facA; // right down
    EA[0] = -1.0*facA; // left e
    EA[1] = -1.0*facA; // right e
    
    // Z couplings
    zcoupl = M_PI*EwAlfaMz/sws/cws;
    facZ = sqrt(zcoupl);
    EZ[0] = (-0.5 + sw2EffMz) * facZ; // left e
    EZ[1] = sw2EffMz * facZ; // right e
    
    sw2Eff[0] = sw2EffMz - 0.0001;
    sw2Eff[1] = sw2EffMz - 0.0002;
    
    // Up type quark Z couplings
    if(s -> iFlav == 1)
    {
        QZ[0] = (0.5 - 2.0/3.0*sw2Eff[0])*facZ;
        QZ[1] = -2.0/3.0*sw2Eff[0]*facZ;
        QZ[2] = (-0.5 + sw2Eff[0]/3.0)*facZ;
        QZ[3] = (sw2Eff[0]/3.0)*facZ;
        
        CAA[0] = ( QA[0]*QA[0] + QA[1]*QA[1] ) * ( EA[0]*EA[0] + EA[1]*EA[1] );
        CAA[1] = ( QA[0]*QA[0] - QA[1]*QA[1] ) * ( EA[0]*EA[0] - EA[1]*EA[1] );
        
        CZZ[0] = ( QZ[0]*QZ[0] + QZ[1]*QZ[1] ) * ( EZ[0]*EZ[0] + EZ[1]*EZ[1] );
        CZZ[1] = ( QZ[0]*QZ[0] - QZ[1]*QZ[1] ) * ( EZ[0]*EZ[0] - EZ[1]*EZ[1] );
        
        CZA[0] = ( QZ[0]*QA[0] + QZ[1]*QA[1] ) * ( EZ[0]*EA[0] + EZ[1]*EA[1] );
        CZA[1] = ( QZ[0]*QA[0] - QZ[1]*QA[1] ) * ( EZ[0]*EA[0] - EZ[1]*EA[1] );
    }
    else
    {
        QZ[0] = (0.5 - 2.0/3.0*sw2Eff[1])*facZ;
        QZ[1] = -2.0/3.0*sw2Eff[1]*facZ;
        QZ[2] = (-0.5 + sw2Eff[1]/3.0)*facZ;
        QZ[3] = (sw2Eff[1]/3.0)*facZ;
        
        CAA[0] = ( QA[2]*QA[2] + QA[3]*QA[3] ) * ( EA[0]*EA[0] + EA[1]*EA[1] );
        CAA[1] = ( QA[2]*QA[2] - QA[3]*QA[3] ) * ( EA[0]*EA[0] - EA[1]*EA[1] );
        
        CZZ[0] = ( QZ[2]*QZ[2] + QZ[3]*QZ[3] ) * ( EZ[0]*EZ[0] + EZ[1]*EZ[1] );
        CZZ[1] = ( QZ[2]*QZ[2] - QZ[3]*QZ[3] ) * ( EZ[0]*EZ[0] - EZ[1]*EZ[1] );
        
        CZA[0] = ( QZ[2]*QA[2] + QZ[3]*QA[3] ) * ( EZ[0]*EA[0] + EZ[1]*EA[1] );
        CZA[1] = ( QZ[2]*QA[2] - QZ[3]*QA[3] ) * ( EZ[0]*EA[0] - EZ[1]*EA[1] );
    }

    P.push_back(23);
    if(mode == 1){
        P.push_back(11);
        P.push_back(-11);
    } else if (mode == 2) {
        P.push_back(12);
        P.push_back(-12);
    } else {
        error("Decay mode not implemented!",12);
    }

    std::cout << acoupl << "\t" << zcoupl << std::endl;
    std::cout << CAA[0] << "\t" << CZA[0] << "\t" << CZZ[0] << std::endl;
}

double DY::XS(double * x, double wgt, MGrid* g) {

    std::vector<double> PS1, Ptot;
    double yFlux, Q;
    double phaseWeight = 0, MEWeight = 0;

    phaseWeight = PS(x);
    if(cuts()){
        MEWeight = ME(g);
    } 

    return MEWeight*phaseWeight;

}

double DY::PS(double * x)
{
    static double eps = 1E-4;
    static double WT = -1.0;
    static double Ymax;
    static double tau, yboost, wt_yb;
    static double r[2];
    static double the_sta, phi_sta;
    static const double wt_the = 2.0;
    static const double wt_phi = 2.0*M_PI;
    static std::vector<double> Pnbar(4), Pn(4), Plics(5), Pq(5);
    static std::vector<double> Px(5), Py(5), Pz(5);
    static double phi_q, tm2_q, tm_q;
    static double Qplus, Qminus;
    static double M1, M2, beta;

    M1 = 0;
    M2 = 0;

    QVec = BreitWigner(QMin,QMax,MBoson,GamBoson,x);
    QTVec = QTGen(iY,qtMax, qtMXY, qtMin, x);
    Ymax = YMaximum(S,QVec.at(1),QTVec.at(1));

    if(Ymax > ybCut) Ymax = ybCut;

    what = QVec.at(1);
    tau = (what/S)*(what/S);
    yboost = Ymax*(2*x[2]-1);
    yb = yboost;
    wt_yb = 2*Ymax;
    x1 = sqrt(tau)*exp(yboost);
    x2 = tau/x1;

    r[0] = x[3];

    if(iY == 1) r[1] = x[4];
    else r[1]=rn();

    the_sta = acos(2*r[0]-1);
    phi_sta = 2*M_PI*r[1];

    if(QVec.at(1) < M1+M2) return 0;

    angle.at(0)=cos(the_sta);
    angle.at(1)=sin(the_sta);
    angle.at(2)=cos(phi_sta);
    angle.at(3)=sin(phi_sta);
    CM.at(0)=sqrt((QVec.at(0)-pow(M1+M2,2))*(QVec.at(0)-pow(M1-M2,2)))/2.0/QVec.at(1);
    CM.at(1)=(QVec.at(0)+M1*M1-M2*M2)/2.0/QVec.at(1);
    CM.at(2)=(QVec.at(0)-M1*M1+M2*M2)/2.0/QVec.at(1);
    beta=2.0*CM.at(0)/QVec.at(1);

    WT = M_PI/2*QVec.at(2)*QTVec.at(2)*wt_yb*wt_the*wt_phi*beta/8.0;
    WT /= pow(2.0*M_PI,3.0);
    WT /= (M_PI*QTVec.at(1));
    WT /= (2*QVec.at(1)*QVec.at(1));

    // In the Collins-Soper Frame
    double R2Inv = 1.0/sqrt(2.0);

    Pnbar.at(0)=0.0;
    Pnbar.at(1)=0.0;
    Pnbar.at(2)=R2Inv;
    Pnbar.at(3)=R2Inv;

    Pn.at(0)=0.0;
    Pn.at(1)=0.0;
    Pn.at(2)=R2Inv;
    Pn.at(3)=R2Inv;

    // Give a random choice of azimuthal angel for boson, in lab frame
    phi_q=2.0*M_PI*rn();
    tm2_q=QVec.at(0)+QTVec.at(0);
    tm_q=sqrt(tm2_q);

    // Massive lepton in CS frame
    Plics.at(0) = CM.at(0)*angle.at(1)*angle.at(2);
    Plics.at(1) = CM.at(0)*angle.at(1)*angle.at(2);
    Plics.at(2) = CM.at(0)*angle.at(0);
    Plics.at(3) = CM.at(1);
    Plics.at(4) = M1;

    // Vector boson 4-momentum in lab frame
    P.at(0).p.at(0) = Pq.at(0) = QTVec.at(1)*cos(phi_q);
    P.at(0).p.at(1) = Pq.at(1) = QTVec.at(1)*sin(phi_q);
    P.at(0).p.at(2) = Pq.at(2) = tm_q*(exp(yb)-exp(-yb))/2.0;
    P.at(0).p.at(3) = Pq.at(3) = tm_q*(exp(yb)+exp(-yb))/2.0;
    P.at(0).p.at(4) = Pq.at(4) = sqrt(-Pq.at(0)*Pq.at(0) - Pq.at(1)*Pq.at(1) - Pq.at(2)*Pq.at(2)+Pq.at(3)*Pq.at(3));

    Qplus = R2Inv * (Pq.at(3)+Pq.at(2));
    Qminus = R2Inv * (Pq.at(3)-Pq.at(2));

    // X, Y, Z unity vectors in the CS frame, given in the lab frame
    Px.at(0) = tm_q*cos(phi_q)/QVec.at(1);
    Px.at(1) = tm_q*sin(phi_q)/QVec.at(1);
    Px.at(2) = Pq.at(2)*QTVec.at(1)/tm_q/QVec.at(1);
    Px.at(3) = Pq.at(3)*QTVec.at(1)/tm_q/QVec.at(1);

    Pz.at(0) = 0.0;
    Pz.at(1) = 0.0;
    Pz.at(2) = Pq.at(3)/tm_q;
    Pz.at(3) = Pq.at(2)/tm_q;

    Py = FindY(QVec,Pq,Px,Pz);

    Px.at(4) = -Px.at(0)*Px.at(0)-Px.at(1)*Px.at(1)-Px.at(2)*Px.at(2)+Px.at(3)*Px.at(3);
    Py.at(4) = -Py.at(0)*Py.at(0)-Py.at(1)*Py.at(1)-Py.at(2)*Py.at(2)+Py.at(3)*Py.at(3);
    Pz.at(4) = -Pz.at(0)*Pz.at(0)-Pz.at(1)*Pz.at(1)-Pz.at(2)*Pz.at(2)+Pz.at(3)*Pz.at(3);

    CStoLab(QVec.at(1),angle,CM,Pq,Px,Py,Pz,P.at(1).p,P.at(2).p);

    P.at(1).SetPt();
    P.at(2).SetPt();
    P.at(1).SetYEta();
    P.at(2).SetYEta();

    return WT;
}

double DY::ME(MGrid *g)
{
    static double weight = 1;
    static double zzProp, zaProp, aaProp,prop;
    static double angEven, angOdd;
    static double coeffEven, coeffOdd;
    static double factor, alphaQ2;

    //QVec: 0 -> Q^2, 1 -> Q, 2 -> dQ
    //angle: 0 -> cos(theta*), 1 -> sin(theta*),
    //       2 -> cos(phi*),   3 -> sin(phi*)
    //CAA: 0 -> Even, 1 -> Odd
    //CZA: 0 -> Even, 1 -> Odd
    //CZZ: 0 -> Even, 1 -> Odd
    
    getGridPoint(g);

    prop = pow(QVec.at(0)-MBoson*MBoson,2)+pow(QVec.at(0)*(GamBoson/MBoson),2);

    zzProp = QVec.at(0)*QVec.at(0)/prop;
    aaProp = 1.0;
    zaProp = QVec.at(0)*(QVec.at(0)-MBoson*MBoson)/prop;

    alphaQ2 = pyalem(QVec.at(0));
    zaProp *= (alphaQ2/EwAlfa);
    aaProp *= pow(alphaQ2/EwAlfa,2);

    angEven = (
        (1.0 + angle.at(0)*angle.at(0)) * (SigS + SigY[0])                 //L0
    +   (1.0 - 3.0*angle.at(0)*angle.at(0))/2.0 * SigY[2]                  //A0
    +   sin(2.0*asin(angle.at(1)))*angle.at(2) * SigY[1]                   //A1
    +   angle.at(1)*angle.at(1)*cos(2.0*acos(angle.at(2)))/2.0 * SigY[2]); //A2

    angOdd = (
        2.0*angle.at(0) * (SigA + SigY[3])                                  //A3
    +   angle.at(1) * angle.at(2) * SigY[4]);                               //A4

    coeffEven = aaProp*CAA[0] + 2.0*zaProp*CZA[0] + zzProp*CZZ[0];
    coeffOdd  = aaProp*CAA[1] + 2.0*zaProp*CZA[1] + zzProp*CZZ[1];

    factor = 2.0*(M_PI/3.0)*(4.0*2.0);

    weight = factor*(coeffEven*angEven + coeffOdd*angOdd);

    return weight;
}
