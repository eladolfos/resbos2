#include "PhaseSpace.hh"

#define pi M_PI

double PhaseSpace::PhaseGen(double *x, std::map<int,TLorentzVector> &p, double *xMass, double s, int nPrimaryPart) const {
    // Initialize
    static int init=0;
    static double z[200];
    static double acc=1E-18;
    static int itmax = 6;
    if(init==0) {
        z[0] = 0;
        for(int i = 1; i < 200; i++) {
            z[i] = z[i-1]+log((double)i);
        }
    }

    // Count Nonzero masses
    double xmt=0;
    int nm = 0;
    for(int i = 0; i < nPrimaryPart; i++) {
        if(xMass[i] > 1E-6) {
            nm++;
            xmt+=xMass[i];
        }
    }
    if(xmt>sqrt(s)) return 0;

    // Generate nPrimaryPart-1 Massless Momenta in infinite phase space
    double extraWeight = 1;
    for(int i = 0; i < nPrimaryPart-1; i++) {
        double cs, sn, f, fac;
        if(i==0) {
            cs=2.0*x[2]-1;
            sn=sqrt(1-cs*cs);
            f=0; // There is one redundant overall phi
            fac=x[3];
        } else {
            cs=2.0*x[1+3*i]-1;
            sn=sqrt(1-cs*cs);
            f=2.0*pi*x[2+3*i];
            fac=x[3+3*i];
        }
        double Q=-log(fac);
        extraWeight*=Q;
        TVector3 q;
        q.SetXYZ(Q*sn*sin(f),Q*sn*cos(f),Q*cs);
        p[i].SetVectM(q,0);
    }

    //Calculate the parameters of the scale transformation
    double r[4] = {0};
    for(int i=0; i < nPrimaryPart-1; i++) {
        for(int k=0; k<4; k++) {
            r[k]+=p[i][k];
        }
    }

    //Calculate the nth vector
    for(int k=0; k<3; k++) {
        p[nPrimaryPart-1][k]=-r[k];
    }
    p[nPrimaryPart-1][3]=sqrt(pow(p[nPrimaryPart-1][0],2)+pow(p[nPrimaryPart-1][1],2)+pow(p[nPrimaryPart-1][2],2));
    r[3]+=p[nPrimaryPart-1][3];
    double rmas=r[3];
    if(rmas==0) return 0;
    double y = sqrt(s)/rmas;
    
    //Scale the Q's to the P's
    for(int i = 0; i < nPrimaryPart; i++) {
        for(int j = 0; j < 4; j++) {
            p[i][j]*=y;
        }
    }

    //Return for weighted massless momenta
    double wt=log(2*pi)*(nPrimaryPart-1)-log(sqrt(s)-p[nPrimaryPart-1][3])*2*(1-nPrimaryPart)-log(sqrt(s))-log(2)-log(p[nPrimaryPart-1][3])-z[2*nPrimaryPart-3];
    if(nm==0) return extraWeight*exp(wt);

    //Massive Particles: Rescale the moemnta by a factor
    double xmax=sqrt(1-pow(xmt/sqrt(s),2));
    double xm2[nPrimaryPart], p2[nPrimaryPart];
    for(int i = 0; i < nPrimaryPart; i++) {
       xm2[i]=pow(xMass[i],2);
       p2[i]=pow(p[i][3],2);
    }
    int iter=0;
    y=xmax;
    double accu=sqrt(s)*acc;
    double e[nPrimaryPart];
    while(iter<itmax){
        double f0=-sqrt(s);
        double g0=0;
        double y2=y*y;
        for(int i = 0; i < nPrimaryPart; i++) {
            e[i]=sqrt(xm2[i]+y2*p2[i]);
            f0+=e[i];
            if(e[i]>0)g0+=p2[i]/e[i];
        }
        if(fabs(f0)>accu&&iter<itmax){
            iter++;
            y=y-f0/(y*g0);
        }else if(fabs(f0)<=accu) {
            iter=itmax+1;
        }
    }
    double v[nPrimaryPart];
    for(int i = 0; i < nPrimaryPart; i++) {
        v[i]=y*p[i][3];
        for(int k=0;k<3;k++){
            p[i][k]=y*p[i][k];
        }
        p[i][3]=e[i];
    }

    //Calculate the mass-effect weight factor
    double wt2=1.0, wt3=0;
    for(int i=0; i<nPrimaryPart;i++){
        if(e[i]>0){
            wt2*=v[i]/e[i];
            wt3+=v[i]*v[i]/e[i];
        }
    }
    double wtm=(2*nPrimaryPart-3)*log(y)+log(wt2/wt3*sqrt(s));

    //Return for weighted massive momenta
    wt+=wtm;
    wt=exp(wt)*extraWeight;
    if(xmt>sqrt(s)) return 0;
    else return wt;
}

double PhaseSpace::PhaseSpace3(double *x,std::map<int,TLorentzVector> &pIn,std::map<int,TLorentzVector> &pOut, double &lx1, double &lx2, double *Mass, double S) const{
    double x1x2min=(Mass[0]*Mass[0]+Mass[1]*Mass[1])/S;
    double zTemp=1.0/((1.0/x1x2min-1.0)*x[5]+1.0);
    lx1=pow(zTemp,x[6]);
    lx2=zTemp/lx1;
    double ls=lx1*lx2*S;
    double jacobian=-pow(zTemp,2)*log(zTemp)*(1.0/x1x2min-1.0);

    pIn[1].SetPxPyPzE(0,0,0.5*sqrt(S)*lx1,0.5*sqrt(S)*lx1);
    pIn[2].SetPxPyPzE(0,0,-0.5*sqrt(S)*lx2,0.5*sqrt(S)*lx2);

    double r[5];
    for(int i=0; i<5; i++){
        r[i]=x[i];
    }

    double yM3 = Mass[0], yM4 = Mass[1];
    double wt=FillMomenta3(r,pIn[1],pIn[2],yM3,yM4,Mass[1],S,pOut);

    return wt*jacobian*0.5/(lx1*lx2*S);
}

double PhaseSpace::FillMomenta3(double *r,TLorentzVector pLab1, TLorentzVector pLab2,double yM3,
                                double yM4,double mt,double S, std::map<int,TLorentzVector> &pOut) const{
    double wt=-1.0;
    TLorentzVector pLab, pCM1,pCM2;
    pLab=pLab1+pLab2;
    double sh = pLab[3]*pLab[3]-pLab[2]*pLab[2];
    double rsh = sqrt(sh);

    //Default Shape
    double yM34 =mt+(sqrt(S)-mt)*r[0];
    double wtYM34=2.0*yM34*(sqrt(S)-mt);

    //Breit-Wigner Shape
    //double yMin=-mw2/sqrt(mw2*Gammaw2);
    //double yMax=(S-mw2)/sqrt(mw2*Gammaw2);

    //double yVar=atan(yMax)*r[0]+(1-r[0])*atan(yMin);
    //double yNorm=atan(yMax)-atan(yMin);
    //double yRes2=mw2+sqrt(mw2*Gammaw2)*atan(yVar);
    //double yRes=sqrt(yRes2);
    //double wtYM34=sqrt(sqrt(mw2*Gammaw2)*yNorm/(cos(yVar)*cos(yVar)));
    //double yM34=yRes;

    if(rsh<yM34 || yM34 < (yM3+yM4)){
        return 0;
    }

    //Generate: q Q' --> g W'
    double rrsh[2];
    for(int i = 0; i < 2; i++) {
        rrsh[i]=r[i+1]; 
    }

    TLorentzVector pWp;
    double wt1 = x2Phase(rrsh,rsh,0.0,yM34,pOut[3],pWp);

    //Generate: W' --> t b
    double rt[2];
    for(int i=0;i<2;i++){
        rt[i]=r[i+3];
    }


    double wt2 = x2Phase(rt,yM34,yM3,yM4,pOut[1],pOut[2]);

    //boost from W' rest frame to CM frame 
    pOut[1].Boost(pWp.BoostVector()); 
    //top=pWp-bottom;
    pOut[2].Boost(pWp.BoostVector());


    //Fill in vectors in the lab frame
    pCM1.SetPxPyPzE(0,0,rsh/2.0,rsh/2.0);
    pCM2.SetPxPyPzE(0,0,-rsh/2.0,rsh/2.0);

    pOut[1].Boost(pLab.BoostVector());
    pOut[2].Boost(pLab.BoostVector());
    pOut[3].Boost(pLab.BoostVector());

    return wtYM34*wt1*wt2/(2.0*pi);
}

double PhaseSpace::x2Phase(double *x,double m12,double m1,double m2,TLorentzVector &p1,TLorentzVector &p2) const {
    double costh=2.0*x[0]-1.0;
    double sinth=sqrt(1-costh*costh);
    double phiSta=2.0*pi*x[1];
    double rsh=m12;
    double sh=rsh*rsh;
    double temp1=(sh+m1*m1-m2*m2)/2.0/rsh;
    double q1cm=sqrt(temp1*temp1-m1*m1);
    double sphi1=sin(phiSta);
    double cphi1=cos(phiSta);
    p1.SetPxPyPzE(q1cm*cphi1*sinth,q1cm*sphi1*sinth,q1cm*costh,temp1);
    p2=-p1;
    p2[3]=m12-p1[3];

    double dPhase2=q1cm/(4.0*rsh*pow(2.0*pi,6));
    double yJaco1=2.0;
    double yJaco2=2.0*pi;
    return yJaco1*yJaco2*pow(2.0*pi,4)*dPhase2;
}

std::vector<double> PhaseSpace::Wresph(double *x, std::vector<double> limits, std::map<int,TLorentzVector> &p, std::vector<double> Mass, double Yg, double S) const {
    double qMin = limits[0];
    double qMax = limits[1];
    double qtMin = limits[2];
    double qtMax = limits[3];
    double yMax = limits[4];

    double YM = Mass[0];
    double YM1 = Mass[1];
    double YM2 = Mass[2];

    double Q2, Q, WtQ2;
    double yMinQ, yMaxQ, yVar, yNorm;
    switch(iMonte){
        case 0:
        case 3:
            Q2 = qMin*qMin+(qMax*qMax-qMin*qMin)*x[0];
            WtQ2 = (qMax*qMax-qMin*qMin);
            break;
        case 1:
            if(qMin == 0) qMin = 1E-7;
            Q2 = qMin*qMin*pow(qMax/qMin,2*x[0]);
            WtQ2 = Q2*log(pow(qMax/qMin,2));
            break;
        case 2:
            yMinQ = (pow(qMin,2)-YM*YM)/(YM*Yg);
            yMaxQ = (pow(qMax,2)-YM*YM)/(YM*Yg);
            yVar = atan(yMaxQ)*x[0]+(1-x[0])*atan(yMinQ);
            yNorm = atan(yMaxQ)-atan(yMinQ);
            Q2 = YM*YM+YM*Yg*tan(yVar);
            WtQ2 = YM*Yg*yNorm/(pow(cos(yVar),2));
            break;
    }
    Q = sqrt(Q2);

    double bQT2 = (5.9-1.2)/(qtMax*qtMax-0.1);
    double qtMax2 = qtMax*qtMax;
    double temp0, temp, cQT, qt2, qt, WtQt2, alpha1=0.2,temp1;
    double qtMin2 = qtMin*qtMin;

    switch(iQt){
        case 0:
            temp0 = exp(-bQT2*qtMin2);
            temp = temp0-exp(-bQT2*qtMax2);
            cQT = bQT2/temp;
            qt2 = -log(temp0-temp*x[1])/bQT2;
            WtQt2 = 1.0/cQT/(temp0-temp*x[1]);
            break;
        case 1:
            temp0 = pow(log(qtMin2/Q2),2);
            temp = pow(log(qtMax2/Q2),2)-temp0;
            cQT = 2.0/temp;
            temp1 = sqrt(temp0+temp*x[1]);
            qt2 = Q2*exp(-temp1);
            WtQt2 = -1.0/cQT/temp1*qt2;
            break;
        case 2:
            qt2 = qtMin2*pow(qtMax2/qtMin2,x[1]);
            WtQt2 = qt2*log(qtMax2/qtMin2);
            break;
        case 3:
            temp0 = pow(qtMin2/qtMax2,alpha1);
            temp1 = temp0 + (1.0-temp0)*x[1];
            temp = pow(temp1,1.0/alpha1);
            qt2 = qtMax2*temp;
            WtQt2 = qtMax2*(1.0-temp0)*temp/alpha1/temp1;
            break;
    }

    qt = sqrt(qt2);

    double tau = Q*Q/S;
    double yb = yMax*(2.0*x[2]-1.0);
    double WtYb = 2.0*yMax;
    double x1 = sqrt(tau)*exp(yb), x2 = tau/x1;
    
}
