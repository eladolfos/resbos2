#include "Process.hh"
#include "Utility.hh"
#include "SudGrid.hh"
#include "TVector3.h"
#include "CxFGrid.hh"
#include "LevinMethod.hh"

#include <chrono>
#include <future>

const int NBessel=60;

double zeroJ0[NBessel+1]={1E-4,2.4048256,5.5200781,8.6537279,11.7915344,14.9309177,18.0710640,
    21.2116366,24.3524715,27.4934791,30.6346065,33.7758202,36.9170984,40.0584258,
    43.1997917,46.3411884,49.4826099,52.6240518,55.7655108,58.9069839,62.0484692,
    65.1899648,68.3314693,69.9022245,73.6145006,77.7560256,80.8975559,84.0390908,
    87.1806298,90.3221726,93.4637188,96.6052680,99.7468199,102.888374,106.029931,
    109.171490,112.313050,115.454613,118.596177,121.737742,124.879309,128.020877,
    131.162446,134.304017,137.445588,140.587160,143.728734,146.870308,150.011883,
    153.153458,156.295034,159.436611,162.578189,165.719767,168.861345,172.002924,
    175.144504,178.286084,181.427665,184.569246,187.710827};

int test = 100;

double testFunc(double x) {
    return exp(-x*x);
}

std::mutex ResumCheck;

std::vector<double> Process::Resum(std::vector<double> Point) {
    std::vector<double> total(nModesResum);
    double Q, Qt, y, y2, Pj, t, u;


    if(HasJet){
       Pj = Point[0];
       Qt = Point[1];
       y = Point[2];
       y2 = Point[3];
    } else {
        Q = Point[0];
        Qt = Point[1];
        y = Point[2];
        double yMax = YMaximum(Q,Qt);
        if(std::abs(y) > yMax) return total;
    }

    double x1, x2;

    kinCorr = 0;
    
    if(HasJet){
        x1 = (sqrt(mB*mB+Pj*Pj)*exp(y2) + Pj*exp(y))/ECM;
        x2 = (sqrt(mB*mB+Pj*Pj)*exp(-y2) + Pj*exp(-y))/ECM;
        Q = sqrt(x1*x2)*ECM;
        t = -x1*ECM*Pj*exp(-y);
        u = -x2*ECM*Pj*exp(y);
        std::cout << x1 << "\t" << x2 << "\n" << -Pj-Qt << "\t" << -sqrt(172*172+pow(Pj+Qt,2))*sinh(y2) << "\t" << sqrt(172*172+pow(Pj+Qt,2))*cosh(y2) << std::endl;
        std::cout << Pj << "\t" << Pj*sinh(y) << "\t" << Pj*cosh(y) << std::endl;
    } else if(kinCorr == 0) {
        x1 = Q/ECM*exp(y);
        x2 = Q/ECM/exp(y);
    } else if(kinCorr == 1) {
        x1 = sqrt(Q*Q+Qt*Qt)/ECM*exp(y);
        x2 = sqrt(Q*Q+Qt*Qt)/ECM/exp(y);
    }

    if(x1 > 1 || x2 > 1) return total;

    for(int j = 0; j < nModesResum; j++) {
        if(j == 1 && y == 0) {
            total[j] = 0;
            continue;
        }
        double resTot = 0;
        if(!fitting) {
            std::vector<OctPoint*> results, resultsTot;
            TVector3 max(Q+10,Qt+30,y+1), min(Q-10,Qt-30,y-1), point(Q,Qt,y);
            TVector3 min2(66,0,-6), max2(116,300,6);
//            sudGrid[j] -> GetPoints(min,max,results);
//            sudGrid[j] -> GetPoints(min2,max2,resultsTot);
//            sudGrid[j] -> GetRoot().GetPoints(min2,max2,resultsTot);
//            std::cout << resultsTot.size() << std::endl;
//            testGrid[j] -> GetPoints(min2,max2,resultsTot);
//            testGrid[j] -> GetPoints(min,max,results);
//            std::cout << resultsTot.size() << std::endl;
//            if(resultsTot.size() > test) {
//                std::cout << test << "\t" << results.size() << std::endl;
//                test += 100;
//            }
            if(results.size() > 1000000){
                OctPoint *data = testGrid[j] -> Interpolate(point,max-point,point-min);
                testGrid[j] -> Insert(data);
                resTot = data -> GetData();
                std::cout << "Interpolated: " << resTot << std::endl;
                double suderr = 1E-4;
                std::function<double(double)> boundZjsudnpt;
                boundZjsudnpt = std::function<double(double)>(std::bind(&Process::Zjsudnpt,this,std::placeholders::_1,Q,Qt,x1,x2,j,Pj,t,u));
                Integrate zjsudnptInt(boundZjsudnpt);
                int i;
                std::vector<std::future<double>> futures(4);
                for(i=0; i < NBessel/4; i++){
                    std::cout << "here" << std::endl;
                    for(int j = 0; j < 4; j++) {
                        double dnLim = zeroJ0[i+j];
                        double upLim = zeroJ0[i+j+1];
                        futures[j] = std::async(std::launch::async,&Integrate::Adzint,zjsudnptInt,dnLim,upLim,1E-16,1E-4,2,2);
                    }
                    double res = 0;
                    for(int j = 0; j < 4; j++) {
//                        double res = zjsudnptInt.Adzint(dnLim, upLim,1E-16,1E-4,2,2);
                        res = futures[j].get();
                        resTot += res;
                    }
                    if(std::abs(res/resTot) < suderr && i > 0) break;
                }

                double bE = zeroJ0[i]/Qt;
                double res2 = ResumAsy(bE,x1,x2,Q*Q,Qt,j,Pj,t,u);
                resTot /= (2*Qt*Qt);
                resTot += res2;
                std::cout << "Exact: " << resTot << std::endl;
            } else {
                double suderr = 1E-6;
                int i;
                std::function<double(double)> boundZjsudnpt;
                boundZjsudnpt = std::function<double(double)>(std::bind(&Process::Zjsudnpt,this,std::placeholders::_1,Q,Qt,x1,x2,j,Pj,t,u));
                Integrate zjsudnptInt(boundZjsudnpt);
//                for(i=0; i < NBessel; i++){
//                    double dnLim = zeroJ0[i];
//                    double upLim = zeroJ0[i+1];
//                    double res = zjsudnptInt.Adzint(dnLim, upLim,1E-16,1E-4,2,2);
//                    std::cout << res << "\t" << resTot << std::endl;
//                    resTot += res;
//                    if(std::abs(res/resTot) < suderr && i > 0) break;
////                std::cout << i << "\t" << resTot << "\t" << std::abs(res/resTot) << std::endl;
//                }
                int nThreads = 4;
                std::vector<std::future<double>> futures(nThreads);
                for(i=0; i < NBessel/nThreads; i++){
                    for(int k = 0; k < nThreads; k++) {
//                        std::function<double(double)> boundZjsudnpt;
//                        boundZjsudnpt = std::function<double(double)>(std::bind(&Process::Zjsudnpt,this,std::placeholders::_1,Q,Qt,x1,x2,j,Pj,t,u));
//                        Integrate zjsudnptInt(boundZjsudnpt);
                        double dnLim = zeroJ0[nThreads*i+k];
                        double upLim = zeroJ0[nThreads*i+k+1];
                        futures[k] = std::async(std::launch::async,&Integrate::Adzint,zjsudnptInt,dnLim,upLim,1E-16,1E-4,2,2);
                    }
                    double res = 0;
                    for(int k = 0; k < nThreads; k++) {
                        res = futures[k].get();
                        resTot += res;
                    }
                    if(std::abs(res/resTot) < suderr && i > 0) {
                        i++;
                        break;
                    }
                }

                double bE = zeroJ0[nThreads*i]/Qt;
                double res2 = ResumAsy(bE,x1,x2,Q*Q,Qt,j,Pj,t,u);
//            std::cout << res2 << std::endl;
                resTot /= (2*Qt*Qt);
                resTot += res2;
//                TVector3 point(Q,Qt,y);
//                OctPoint *data = new OctPoint(point,resTot);
//                sudGrid[j] -> GetRoot().Insert(data);
//                testGrid[j] -> Insert(data);
//                for(int j = 0; j < 20; j++) {
//                    zjsudnptInt.ScaleFunc(2*j);    
//                    double res =  zjsudnptInt.AdaptiveIntegrate(0,11.7915,1E-16,1E-6,0)*pow(-1,j)/(pow(2,2*j)*pow(TMath::Factorial(j),2));
//                    resTot += res;
//                    std::cout << resTot << std::endl;
//                    if(std::abs(res/resTot) < 1E-4) break;
//                }
//              i=5;
//              double bE = zeroJ0[i]/Qt;
//            double res2 = ResumAsy(bE,x1,x2,Q*Q,Qt,j,Pj,t,u);
//            resTot /= (2*Qt*Qt);
//            std::cout << resTot << "\t" << res2 << std::endl;
//            resTot += res2;
////                exit(-1);
            }
        } else {
            double suderr = 1E-4;
            std::function<double(double)> boundZjsudnpt;
            boundZjsudnpt = std::function<double(double)>(std::bind(&Process::Zjsudnpt,this,std::placeholders::_1,Q,Qt,x1,x2,j,Pj,t,u));
            Integrate zjsudnptInt(boundZjsudnpt);
            int i;
            for(i=0; i < 20; i++){
                double dnLim = zeroJ0[i];
                double upLim = zeroJ0[i+1];
                double res = zjsudnptInt.Adzint(dnLim, upLim,1E-16,1E-4,2,2);
                resTot += res;
                if(std::abs(res/resTot) < suderr && i > 0) break;
            }

            double bE = zeroJ0[i]/Qt;
            double res2 = ResumAsy(bE,x1,x2,Q*Q,Qt,j,Pj,t,u);
            resTot /= (2*Qt*Qt);
            resTot += res2;
        }

        double HardPart;
        double mu = C2*Q;

        if(scheme == "CFG") {
            if(HasJet) {
                double s = Q*Q;
                double t = -x1*ECM*Pj*exp(-y);
                double u = -x2*ECM*Pj*exp(y);
                HardPart = HJet(mu,Pj,s,t,u);
            } else {
                HardPart = H(mu);
            }
        } else if(scheme == "CSS") {
            HardPart = 1.0;
        }

        SetCoupling(Q);
        total[j] = resTot*coupl*hbarc2/ECM/ECM*2*Qt*HardPart;
    }

    return total;

}

std::mutex cfcfLock;

double Process::Zjsudnpt(double z, double Q, double Qt, double x1, double x2, int mode, double Pj, double t, double u) {
    double sB = z/Qt;
    double nonPert = NonPert(sB,Q,x1,x2);
    if(nonPert < 1E-16) return 0;

    double sud;
    if(HasJet) {
        sud = Sudakov(sB,Q,Pj,t,u);
    } else if(fitting) {
        sud = SearchSudMap(sB,Q);
    } else {
        sud = Sudakov(sB,Q); //SearchSudMap(sB,Q);
    }

    double cfcf;
    try{
        cfcf = CxfCxf(sB,x1,x2,mode);
    } catch(const std::runtime_error &error) {
        std::cout << "here" << sB << "\t" << error.what() << std::endl;
        exit(-1);
    }

//    cfcfLock.lock();
//    std::cout << sB << "\t" << sud << "\t" << nonPert << "\t" << cfcf << std::endl;
//    cfcfLock.unlock();

    return z*sud*cfcf*nonPert*BesJ0(z);
}

//double Process::Zjsudnpt(double z, double Q, double Qt, double x1, double x2, int mode, double Pj, double t, double u) {
//    double sB = z/Qt;
//    std::cout << sB << std::endl;
//    double nonPert = NonPert(sB,Q,x1,x2);
//    if(iNptCut == 1) return 0;
//
//    double sud;
//    if(HasJet) {
//        sud = Sudakov(sB,Q,Pj,t,u);
//    } else if(fitting) {
//        sud = SearchSudMap(sB,Q);
//    } else {
//        sud = Sudakov(sB,Q); //SearchSudMap(sB,Q);
//    }
//
//    double cfcf;
//    try{
//        cfcf = CxfCxf(sB,x1,x2,mode);
//    } catch(const std::runtime_error &error) {
//        std::string file = "qqCxfCxf";
//        cxfGrid[1] -> WriteGrid(file);
//        exit(-1);
//    }
//
//    return z*BesJ0(z)*sud*cfcf*nonPert;
//}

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
//    if(exponent>20.0) {
//        iNptCut = 1;
//        return 0;
//    }
    
    iNptCut = 0;
    return exp(-exponent);
}

double Process::Sudakov(double b, double Q, double Pj, double t, double u) {
    double bStar=b/(sqrt(1+pow(b/bMax,2)));

    double upLim = 2*log(C2*Q);
    double dnLim = 2*log(C1/bStar);

    auto boundSudInt = std::function<double(double)>(std::bind(&Process::SudInt,this,std::placeholders::_1,Q,Pj,t,u));
    Integrate sudInt(boundSudInt);
    if(upLim > dnLim) {
        return exp(-sudInt.Adzint2(dnLim, upLim,aerr,rerr,2,2));
    } else {
        return exp(sudInt.Adzint2(upLim, dnLim,aerr,rerr,2,2));
    }
}

double Process::SudInt(double dlmu2, double Q, double Pj, double t, double u){
    double amu = sqrt(exp(dlmu2));
    double sAlpi = pdf -> Alpi(amu);
    int nfEff = pdf -> NFL(amu);
    if(nfEff > 5) nfEff = 5;

    double sQ = C2*Q;
    double dlQ = log(sQ*sQ)-dlmu2;
    double sudInt = GetA(nfEff,sAlpi)*dlQ;
    sudInt += GetB(nfEff,sAlpi);
    if(HasJet) {
        sudInt += GetD(nfEff,sAlpi)*log(R*R);
    }
    if(HasTop) {
        sudInt += GetM(nfEff,sAlpi)*(log(pow((Q*Q-mt*mt)/R,2)/(Pj*Pj)/Q/Q)+log(Q*Q/mt/mt));
    }
    
    return sudInt;
}

double Process::ResumAsy(double b, double x1, double x2, double s, double qt, int mode, double Pj, double t, double u) {
    double dbe=1.0/(b*qt*qt);
    double fic0 = FIC(b,x1,x2,s,qt,mode,Pj,t,u);
    double fic1 = (FIC(b+dbe/2.0,x1,x2,s,qt,mode,Pj,t,u)-FIC(b-dbe/2.0,x1,x2,s,qt,mode,Pj,t,u))/dbe;
    double fic2 = (FIC(b+dbe,x1,x2,s,qt,mode,Pj,t,u)-2.0*FIC(b,x1,x2,s,qt,mode,Pj,t,u)+FIC(b-dbe,x1,x2,s,qt,mode,Pj,t,u))/dbe/dbe;
    double fis0 = FIS(b,x1,x2,s,qt,mode,Pj,t,u);
    double fis1 = (FIS(b+dbe/2.0,x1,x2,s,qt,mode,Pj,t,u)-FIS(b-dbe/2.0,x1,x2,s,qt,mode,Pj,t,u))/dbe;
    double fis2 = (FIS(b+dbe,x1,x2,s,qt,mode,Pj,t,u)-2.0*FIS(b,x1,x2,s,qt,mode,Pj,t,u)+FIS(b-dbe,x1,x2,s,qt,mode,Pj,t,u))/dbe/dbe;
    double t1 = b*qt-M_PI/4.0;
    double t2 = cos(t1);
    double t3 = sin(t1);
    double t4 = 1.0/qt;
    double yic = t2*(-t4*t4*fic1)+t3*(-t4*fic0+t4*t4*t4*fic2);
    double yis = t2*(t4*fis0-t4*t4*t4*fis2)+t3*(-t4*t4*fis1);

    return 0.5*(yic-yis);
}

std::vector<double> Process::FICIS(double b,double x1, double x2, double s, double qt, int mode, double Pj, double t, double u) {
    std::vector<double> results;
    results.resize(3);

    results[0] = 1.0/(b*qt);
    results[1] = sqrt(2*b/M_PI/qt);
    results[2] = NonPert(b,sqrt(s),x1,x2)*Sudakov(b,sqrt(s),Pj,t,u)*CxfCxf(b,x1,x2,mode);
    return results;
}

double Process::FIC(double b,double x1, double x2,double s, double qt, int mode, double Pj, double t, double u) {
    std::vector<double> results = FICIS(b,x1,x2,s,qt,mode,Pj,t,u);
    double t3=p00+p02*results[0]*results[0]+p04*pow(results[0],4);
    return results[1]*t3*results[2];
}

double Process::FIS(double b,double x1, double x2,double s, double qt, int mode, double Pj, double t, double u) {
    std::vector<double> results = FICIS(b,x1,x2,s,qt, mode,Pj,t,u);
    double t3=q01*results[0]+q03*pow(results[0],3);
    return results[1]*t3*results[2];
}

