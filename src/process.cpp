/********************************************************************
 * Class for each process.
 * Each class inherits from the Process Class, which contains
 *    variables and functions general to all the processes.
 ********************************************************************/

#include "process.h"

ProcessFactory::ProcessFactory()
{
  Register("WP", &Wpm::Create);
  Register("WM", &Wpm::Create);
  Register("ZU", &DY::Create);
  Register("ZD", &DY::Create);
  Register("HIGGS", &Higgs::Create);
  Register("AA", &AA::Create);
  Register("AG", &AG::Create);
  Register("ZZ", &ZZ::Create);
  Register("ZG", &ZG::Create);
  Register("WW", &WW::Create);
}

void ProcessFactory::Register(const std::string &ProcessName, CreateProcessFn pfnCreate)
{
  m_ProcessMap[ProcessName] = pfnCreate;
}

Process *ProcessFactory::CreateProcess(const std::string &ProcessName)
{
  ProcessMap::iterator it = m_ProcessMap.find(ProcessName);
  if(it!=m_ProcessMap.end()) return it->second();
  else return NULL;
}

void Process::getGridPoint(MGrid *g) {
    SigS = 0.0;
    SigY[0] = 0.0;
    SigY[1] = 0.0;
    SigY[2] = 0.0;
    SigY[3] = 0.0;
    SigY[4] = 0.0;

//    if(iYpiece == 1) {
//       g -> ThreeYInterp(QVec.at(1),QTVec.at(1),yb);
//    } else {
       g -> ThreeDInterp(QVec.at(1),QTVec.at(1),yb);
//    }

    SigS = g->SigS;
    SigA = g->SigA;
    SigY[0] = g->SigY[0];
    SigY[1] = g->SigY[1];
    SigY[2] = g->SigY[2];
    SigY[3] = g->SigY[3];
    SigY[4] = g->SigY[4];
    
}

std::vector<double> BreitWigner(double QMin, double QMax, double M, double G, double* x) {
    std::vector<double> QVec;

    double YMin = ((QMin*QMin)-M*M)/(M*G);
    double YMax = ((QMax*QMax)-M*M)/(M*G);
    double YVar = atan(YMax)*x[0]+(1.0-x[0])*atan(YMin);
    double YNorm = atan(YMax)-atan(YMin);
    
    QVec.push_back(M*M+M*G*tan(YVar));
    QVec.push_back(sqrt(QVec.at(0)));
    QVec.push_back(M*G*YNorm/(cos(YVar)*cos(YVar)));

    return QVec;
}

std::vector<double> QTGen(int iY, double qtMax, double qtMXY, double qtMin, double* x) {
    double bQT2, qt2Max, qt2Min, temp0, temp, cQT2;
    std::vector<double> QTVec;

    if(iY == 0) {
        bQT2=(5.9-1.2)/(qtMax*qtMax-0.1);
        qt2Max=qtMax*qtMax;
    } else {
        bQT2=(5.9-1.2)/(qtMXY*qtMXY-0.1);
        qt2Max=qtMXY*qtMXY;
    }

    qt2Min = qtMin*qtMin;
    temp0 = exp(-bQT2*qt2Min);
    temp = temp0-exp(-bQT2*qt2Max);
    cQT2 = bQT2/temp;

    QTVec.push_back(-log(temp0-temp*x[1])/bQT2);
    QTVec.push_back(sqrt(QTVec.back()));
    QTVec.push_back(1.0/cQT2/(temp0-temp*x[1]));

    return QTVec;
}

double YMaximum(double S, double Q, double QT) {
    double T1,T2,T3;

    T1 = S*S+Q*Q;
    T2 = sqrt(QT*QT+Q*Q);
    T3 = 2.0*S*T2;
    return acosh(T1/T3);
}

std::vector<double> FindY(std::vector<double> QVec,std::vector<double> Q, std::vector<double> X, std::vector<double> Z) {
    std::vector<double> Y(5);

    Y.at(0) = Q.at(3)*X.at(2)*Z.at(1) - Q.at(2)*X.at(3)*Z.at(1) - Q.at(3)*X.at(1)*Z.at(2) + Q.at(1)*X.at(3)*Z.at(2) + Q.at(2)*X.at(1)*Z.at(3) - Q.at(1)*X.at(2)*Z.at(3);


    Y.at(1) = -Q.at(3)*X.at(2)*Z.at(0) + Q.at(2)*X.at(3)*Z.at(0) + Q.at(3)*X.at(0)*Z.at(2) - Q.at(0)*X.at(3)*Z.at(2) - Q.at(2)*X.at(0)*Z.at(3) + Q.at(0)*X.at(2)*Z.at(3);

    Y.at(2) = Q.at(3)*X.at(1)*Z.at(0) - Q.at(1)*X.at(3)*Z.at(0) - Q.at(3)*X.at(0)*Z.at(1) + Q.at(0)*X.at(3)*Z.at(1) + Q.at(1)*X.at(0)*Z.at(3) - Q.at(0)*X.at(1)*Z.at(3);

    Y.at(3) = -Q.at(2)*X.at(1)*Z.at(0) + Q.at(1)*X.at(2)*Z.at(0) + Q.at(2)*X.at(0)*Z.at(1) - Q.at(0)*X.at(2)*Z.at(1) - Q.at(1)*X.at(0)*Z.at(2) + Q.at(0)*X.at(1)*Z.at(2);

    // Correct to Bjorken-Drell Metric
    Y.at(3) = - Y.at(3);
    for(int i = 0; i < 3; i++) {
        Y.at(i) = Y.at(i)/QVec.at(1);
    }

    return Y;
}


void CStoLab(double Q, std::vector<double> angle, std::vector<double> CM, std::vector<double> Pq, std::vector<double> Px, std::vector<double> Py, std::vector<double> Pz, std::vector<double>& P1, std::vector<double>& P2) {
    for(int i = 0; i < 4; i++) {
        P1.at(i)=CM.at(1)*Pq.at(i)/Q+CM.at(0)*(angle.at(1)*angle.at(2)*Px.at(i)+angle.at(1)*angle.at(3)*Py.at(i)+angle.at(0)*Pz.at(i));
        P2.at(i)=CM.at(2)*Pq.at(i)/Q+CM.at(0)*(-angle.at(1)*angle.at(2)*Px.at(i)-angle.at(1)*angle.at(3)*Py.at(i)-angle.at(0)*Pz.at(i));
    }

    P1.at(4)=-P1.at(0)*P1.at(0)-P1.at(1)*P1.at(1)-P1.at(2)*P1.at(2)+P1.at(3)*P1.at(3);
    P2.at(4)=-P2.at(0)*P2.at(0)-P2.at(1)*P2.at(1)-P2.at(2)*P2.at(2)+P2.at(3)*P2.at(3);

    return;
}

double Process::scale(std::vector<double> P1, std::vector<double> P2){
    std::vector<double> Ptot;
    switch (iScale) {
        case 1:
            Q=what;
            break;
        case 2:
            Etot=0.0;
            for(int j = 0; j < nPrimary; j++){
//                Etot += sqrt(pT[j]*pT[j]+xMass[j]*xMass[j]);
            }
            Q=Etot/(double)nPrimary;
            break;
        case 3:
            Etot=0.0;
            for(int j = 0; j < nPrimary; j++){
//                Etot += sqrt(pT[j]*pT[j]+xMass[j]*xMass[j]);
            }
            Q=Etot;
            break;
        case 4:
            Q=MBoson;
            break;
        case 5:
            for(int i=0; i<4; i++){
                Ptot.push_back(P1.at(i)+P2.at(i));
            }
            Q=dot(Ptot,Ptot);
            Q=sqrt(Q);
            break;
        case 6:
            for(int i=0; i<4; i++){
                Ptot.push_back(P1.at(i)+P2.at(i));
            }
            Q=dot(Ptot,Ptot);
            Q=sqrt(Q)/2.0;
            break;
        case 7:
            for(int i=0; i<4; i++){
                Ptot.push_back(P1.at(i)+P2.at(i));
            }
            Q=dot(Ptot,Ptot);
            Q=sqrt(Q)*2.0;
            break;
        case 8:
            Q=sqrt(P1.at(1)*P1.at(1)+P1.at(2)*P1.at(2))
             +sqrt(P2.at(1)*P2.at(1)+P2.at(2)*P2.at(2));
            Q=Q/2.0;
            break;
        defaul:
            error(" NO SUCH SCALE CHOICE!",100);
    }

    return Q;

}

bool Process::cuts() {
    std::vector<double> p34;
    double pT34, M34, MT34;

    // Construct P34
    p34.push_back(P.at(1).Px()+P.at(2).Px());
    p34.push_back(P.at(1).Py()+P.at(2).Py());
    p34.push_back(P.at(1).Pz()+P.at(2).Pz());
    p34.push_back(P.at(1).E()+P.at(2).E());

    // Construct pT34, M34, MT34
    pT34 = sqrt(p34.at(0)*p34.at(0)+p34.at(1)*p34.at(1));
    M34 = sqrt(p34.at(3)*p34.at(3)-pT34*pT34-p34.at(2)*p34.at(2));
    MT34 = sqrt(pT34+M34);

    // Cut on Invariant Mass
    if(M34 > QMax || M34 < QMin) return false;
    // Cut on qT of Boson
    if(pT34 > qtMax || pT34 < qtMin) return false;
    // Cut on rapidity of the Boson
    if(fabs(P.at(0).Y()) > ybCut) return false;
    // Cut on final state leptons
    // -> pT cuts
    if(P.at(1).Pt() > pteCut) return false;
    if(P.at(2).Pt() > pteCut) return false;
    if(P.at(1).Pt() < ptnCut) return false;
    if(P.at(2).Pt() < ptnCut) return false;
    // -> Rapidity cuts
    if(fabs(P.at(1).Y()) > yeCut) return false;
    if(fabs(P.at(2).Y()) > yeCut) return false;

    // Pass all cuts
    return true;
}

double pyalem(double Q2) {
    double alpha, alpha0, alphaMZ;
    double aempi, rpigg;

    alpha0 = 1.0/137.04;
    alphaMZ = 1.0/128.8;

    aempi = alpha0/(3*M_PI);
    if(Q2 < 0.09) {
        rpigg = aempi*(13.4916+log(Q2))+0.00835*log(1+Q2);
    } else if(Q2 < 9) {
        rpigg = aempi*(16.3200+2*log(Q2))+0.00238*log(1+3.927*Q2);
    } else if(Q2 < 1E4) {
        rpigg = aempi*(13.4955+3*log(Q2))+0.00165+0.00299*log(1+Q2);
    } else {
        rpigg = aempi*(13.4955+3*log(Q2))+0.0221+0.00293*log(1+Q2);
    }

    alpha = alpha0/(1.0-rpigg);

    return alpha;
}
