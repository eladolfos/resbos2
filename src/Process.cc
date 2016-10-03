#include "Process.hh"
#include "Grid.hh"
#include "Error.hh"
#include "Crossing.hh"
#include "Utility.hh"
#include "CxFGrid.hh"
#include "SudGrid.hh"
#include "TVector3.h"

#include <iomanip>
#include <future>

#define pi M_PI
#define pi2 pi*pi
#define NC 3.0
#define CA NC
#define CF (NC*NC-1)/(2*NC)
#define EULER 0.577215664901
#define ZETA3 1.2020569032
#define B0 2.0*exp(-EULER)

void ProgressBar(double progress) {
    const int barWidth = 100;
    std::cout << "[";
    int pos = barWidth * progress;
    for(int i = 0; i < barWidth; i++) {
        if(i < pos) std::cout << "=";
        else if(i==pos) std::cout << ">";
        else std::cout << " ";
    }
    std::cout << "] " << int(progress*100.0) << " %\r";
    std::cout.flush();
}

std::vector<double> ReadInput(std::string name) {
    ifstream f(name);
    std::vector<double> result;
    std::string line;
    while(getline(f,line)) result.push_back(atof(line.c_str()));
    f.close();

    return result;
}
        
void Process::CheckScheme() {
    if(HasJet) {
        throw std::runtime_error("ERROR: CSS not implemented for jet processes!");
    } else if(HasTop) {
        throw std::runtime_error("ERROR: CSS not implemented for top processes!");
    }
}

constexpr double guessFunc(const double Q, const double y) {
    return 8.79837*pow(Q,0.495404)*exp(-0.0491157*pow(fabs(y),1.88376));
}


void Process::Initialize(Settings *s){
    SetProcess(s->GetSetting<std::string>("process")); 
    SetPDFInfo(s->GetSetting<std::string>("pdf")); 
    SetPDFNum(s->GetSetting<int>("iset"));
    if(s->GetSetting<std::string>("Xsec") == "total") incY = true;
    else incY = false;

    beam = s->GetSetting<int>("beam");
    kinCorr = s->GetSetting<int>("kinCorr");
    A = s -> GetSetting<int>("AOrder");
    B = s -> GetSetting<int>("BOrder");
    C = s -> GetSetting<int>("COrder");
    HOrder = s -> GetSetting<int>("HOrder");
    FSR = s -> GetSetting<int>("FSR");
    iNonPert = s -> GetSetting<int>("iNonPert");
    iCFlags = s -> GetSetting<int>("CFlags");
    iProc = s -> GetSetting<int>("iProc");
    ngag = s -> GetSetting<int>("ngag");
    fractN = s -> GetSetting<double>("fractN");
    ECM = s -> GetSetting<double>("ECM");
    R = s -> GetSetting<double>("R");
    bMax = s -> GetSetting<double>("bMax");
    std::string gees = s -> GetSetting<std::string>("g");
    std::stringstream ss(gees);
    double i;
    while( ss >> i) {
        g.push_back(i);
        if(ss.peek() == ',' || ss.peek() == ' ') ss.ignore();
    }

    Q0 = s -> GetSetting<double>("Q0");
    md = s -> GetSetting<double>("md");
    mu = s -> GetSetting<double>("mu");
    ms = s -> GetSetting<double>("ms");
    mc = s -> GetSetting<double>("mc");
    mb = s -> GetSetting<double>("mb");
    mw = s -> GetSetting<double>("MW");
    mz = s -> GetSetting<double>("MZ");
    mt = s -> GetSetting<double>("MT");

    double r2 = sqrt(2);

    SetNDim();
    ps.SetECM(ECM);
    ps.SetNPrimaryPart(2);
    ps.SetIMonte(2);
    ps.SetIQt(0);
    std::vector<double> Mass = {mz,0,0};
    ps.SetMass(Mass);
    ps.SetQRange(s -> GetSetting<double>("Qmin"), s -> GetSetting<double>("Qmax"));
    ps.SetQtRange(s -> GetSetting<double>("Qtmin"), s -> GetSetting<double>("Qtmax"));

    mw2=pow(mw,2);
    mz2=pow(mz,2);

    ewDelA=0.0591+40.0/9.0*ewAlpha/pi*log(mz/91.187);

    ewAMZ=ewAlpha/(1.0-ewDelA);
    ewA=pi*ewAlpha/r2/gmu;

//    double alpiMT =  alpi(mt);

    ewDelRho = 3.0*gmu*pow(mt,2)/8/r2/pi2;
//    ewDelRho *= (1-2.0/3.0*(pi2/3+1)*alpiMT);
    ewRho = 1.0/(1.0-ewDelRho);

    //On-shell scheme
    sw2 = 1.0-mw2/mz2;
    sw = sqrt(sw2);
    cw2 = 1-sw2;
    cw = sqrt(cw2);

    //Calculate delta_r using Mw
    A02 = pi*ewAMZ/r2/gmu;
    ewDelR = 1 - A02/mw2/sw2;

    ewDelKA = ewDelA - ewDelR;

    sw2EffMz = 0.23143;
    sw2Eff = sw2EffMz;

    swEff = sqrt(sw2Eff);
    cwEff = sqrt(1-sw2Eff);
    twEff = swEff/cwEff;

    aem = r2*mw2*gmu*sw2/pi;
    aemEZ=1.0/128.937;
    alphaEmMz = ewAMZ;
    gWeak2 = aem*4*pi/sw2;
    gWeak = sqrt(gWeak2);
    gFermi = pi*aem/r2/sw2/mw2;

    // L/R Quark Couplings
    QU = 2.0/3.0;
    QD = -1.0/3.0;
    XLU = 1.0-2.0*sw2Eff*QU;
    XLD = -1.0-2.0*sw2Eff*QD;
    XRU = -2.0*QU*sw2Eff;
    XRD = -2.0*QD*sw2Eff;

    QE = -1.0;
    XLE = -1.0-2.0*sw2Eff*QE;
    XRE = -2.0*QE*sw2Eff;

    wCoupl = r2*mw2*gmu/2.0;
    zCoupl = pi*alphaEmMz/sw2/cw2;
    aCoupl = r2*mw2*gmu*2*sw2;
    hCoupl = r2*gmu*pi/576;

    gamW = gFermi*pow(mw,3)/6/pi/r2*9;
    gamW2 = gamW*gamW;

    gamZNLO = 2.4842748929110021;

    SetC1C4();
}

void Process::InitSudGrid() {
    TVector3 min(66,0,-6), max(116,300,6);
    TVector3 mid = max+min;
    mid *= 0.5;
    TVector3 step = max-min;
    step *= 0.5;
    for(int i = 0; i < nModesResum; i++) {
        OctNode root(mid,step);
        OctNode *r = new OctNode(mid,step);
        OctTree *grid = new OctTree(root);
        sudGrid.push_back(grid);
        testGrid.push_back(r);
    }
}

void Process::InitCxFGrid() {
    CxFValues.open("CxF.out");
    for(int k = 1; k < 6; k++) {
//        if(bReCxF) {
//            std::string filename = "CxF_" + std::to_string(k) + ".out";
//            std::string filename2 = "CxF_" + std::to_string(-k) + ".out";
//            CxFGridIn[k].open(filename);
//            CxFGridIn[-k].open(filename2);
//            CxFGrid *cxfPlus = new CxFGrid();
//            CxFGrid *cxfMinus = new CxFGrid();
//
//            std::string line;
//            while(std::getline(CxFGridIn[k],line)) {
//                std::vector<std::string> tokens;
//                std::istringstream iss(line);
//                copy(std::istream_iterator<std::string>(iss),
//                        std::istream_iterator<std::string(),
//                        back_inserter(tokens));
//                double x = atof(tokens[0].c_str());
//                double b = atof(tokens[1].c_str());
//                double cxf = atof(tokens[2].c_str());
//                cxfPlus -> AddEntry(x,b,cxf);
//            }
//
//            while(std::getline(CxFGridIn[-k],line)) {
//                std::vector<std::string> tokens;
//                std::istringstream iss(line);
//                copy(std::istream_iterator<std::string>(iss),
//                        std::istream_iterator<std::string(),
//                        back_inserter(tokens));
//                double x = atof(tokens[0].c_str());
//                double b = atof(tokens[1].c_str());
//                double cxf = atof(tokens[2].c_str());
//                cxfMinus -> AddEntry(x,b,cxf);
//            }
//
//            cxfGrid[k] = cxfPlus;
//            if(k!=0) cxfGrid[-k] = cxfMinus;
//
//            CxFGridIn[k].close();
//            CxFGridIn[-k].close();
//        } else {
//            if(bWriteOutCxF) {
//                std::string filename = "CxF_" + std::to_string(k) + ".out";
//                std::string filename2 = "CxF_" + std::to_string(-k) + ".out";
//                CxFGridOut[k].open(filename);
//                CxFGridOut[-k].open(filename2);
//            }
            CxFGrid *cxfPlus = new CxFGrid();
            CxFGrid *cxfMinus = new CxFGrid();
            for(int i = 0; i < nX; i++) {
                double x = pow(10,-6*(double)i/(double)nX);
                for(int j = 0; j < nB; j++) {
                    double b = 10*pow(10,-9*(double)(j)/(double)nB);
                    bPt = b;
                    double bs = bStar(b);
                    double mu = C3/bs;
                    int nfEff = pdf -> NFL(mu); 
                    cxfPlus->AddEntry(x,b,SearchCxFMap(k,x,mu,nfEff));
                    if(k!=0){
                        if(k==1||k==2) cxfMinus->AddEntry(x,b,SearchCxFMap(-k,x,mu,nfEff));
                        else cxfMinus -> AddEntry(x,b,SearchCxFMap(k,x,mu,nfEff));
                    }
                    if(bWriteOutCxF) {
                        CxFGridOut[k] << x << "\t" << b << "\t" << cxfPlus->GetEntry(x,b) << std::endl;
                        CxFGridOut[-k] << x << "\t" << b << "\t" << cxfMinus->GetEntry(x,b) << std::endl;
                    }
                    ProgressBar((double)((k-1)*nX*nB+i*nB+j)/(double)(5*nX*nB));
                }
            }
            cxfGrid[k] = cxfPlus;
            if(k!=0) cxfGrid[-k] = cxfMinus;
//            if(bWriteOutCxF) {
//                CxFGridOut[k].close();
//                CxFGridOut[-k].close();
//            }
//        }
    }
    CxFValues.close();
    std::cout << "\r" << std::endl;
    double x = 0.9375602399573626, b = 0.03733056573857667;
    double bs = bStar(b);
    double mu = C1/bs;
    int nf = pdf -> NFL(mu);
    for(int i = 1; i < 6; i++) {
        std::cout << i << "\t" << cxfGrid[i] -> GetPoint(x,b,4,4) << "\t" << SearchCxFMap(i,x,mu,nf) << std::endl;
        std::cout << -i << "\t" << cxfGrid[-i] -> GetPoint(x,b,4,4) << "\t" << SearchCxFMap(-i,x,mu,nf) << std::endl;
    }
}

void Process::InitCrossingGrid(Settings *settings) {
    crossingGrid = new CxFGrid();
    for(int i = 0; i < nQ; i++) {
        double Q = settings -> GetSetting<double>("Qmin")-10+(settings->GetSetting<double>("Qmax")-settings->GetSetting<double>("Qmin")+20)/nQ*i;
        for(int j = 0; j < nY; j++) {
            double y = settings -> GetSetting<double>("yMin")-2+(settings->GetSetting<double>("yMax")-settings->GetSetting<double>("yMin")+4)/nY*j;
            Brent b(this,Q,y,1E-3);
            double qtCross;
            try{
                qtCross = b.CalcRoot(10,settings->GetSetting<double>("qtMax"));
                if(std::abs(y) > YMaximum(Q,qtCross)) {
                    qtCross = settings->GetSetting<double>("qtMax");
                }
            } catch(const std::runtime_error& error) {
                qtCross = settings -> GetSetting<double>("qtMax");
            }
            crossingGrid -> AddEntry(Q,y, qtCross);
            ProgressBar((double)(i*nY+j)/(double)(nQ*nY));
        }
    }
}

void Process::InitGrid(std::vector<double> _Q, std::vector<double> _Qt, std::vector<double> _y) {
    std::cout << "Generating the resummation grid. This may take a few minutes..." << std::endl;
    std::vector<double> values;
    int i = 0;
    for(auto Q : _Q) {
        for(auto Qt : _Qt) {
            for(auto y : _y) {
                std::vector<double> point = {Q,Qt,y};
                values = Resum(point);
                if(incY) {
                    std::vector<double> asym = Asym(point);
                    std::vector<double> pert = Pert(point);
                    for(auto a : asym) values.push_back(a);
                    for(auto p : pert) values.push_back(p);
                }
                grid.AddPoint(Q,Qt,y,values);
                ProgressBar((double)(i++)/(double)(_y.size()*_Qt.size()*_Q.size()));
            }
        }
    }
}

void Process::InitGrid(std::string name) {
    grid.Read(name);
}

void Process::SaveGrid() {
    TString name = ProcessName + "_" + PDFName + ".out";
    grid.Save(name);
}

void Process::SaveGrid(std::string name) {
    grid.Save(name);
}

void Process::SetC1C4() {
    switch(iCFlags){
        case 1:
            C2 = 1;
            C1 = C2*B0;
            C3 = B0;
            C4 = C2;
            break;
        case 2:
            C2 = 0.5;
            C1 = C2*B0;
            C3 = B0;
            C4 = C2;
            break;
        case 3:
            C2 = 0.25;
            C1 = C2*B0;
            C3 = B0;
            C4 = C2;
            break;
        case 4:
            C2 = 2.0;
            C1 = C2*B0;
            C3 = B0;
            C4 = C2;
            break;
        case 5:
            C2 = 1.0;
            C1 = 0.5;
            C3 = B0;
            C4 = C2;
            break;
        default:
            throw std::runtime_error("Process: Invalid iCFlag");
    }
}

std::function<double(double*,double)> Process::GetXSect() {
    auto func = [this](double *x, double wgt){ return XSect(x, wgt); };
    return func;
}

std::mutex PhaseSpaceLock;

double Process::XSect(double *x, double wgt) {
    PhaseSpaceLock.lock();
    double PSwt = ps.Wresph(x,gamB);
    std::vector<double> Point = ps.GetPSPoint();
    std::vector<TLorentzVector> momenta = ps.GetMomentum(); 
    PhaseSpaceLock.unlock();
    if(YMaximum(Point[0],Point[1]) < std::abs(Point[2])) return 0;
    std::vector<double> PointCalc = {Point[0], Point[1], Point[2]};
    if(PSwt == 0) return 0;
    std::vector<double> resum(nModesResum), pert(nModesPert), asym(nModesAsym);
    pert = Pert(PointCalc);
    double wgt2[7];
        resum = Resum(PointCalc);

//    if(crossingGrid -> GetPoint(Point[0],Point[2],4,4) < Point[1]) {
//        wgt2[0] = 0;
//        wgt2[1] = 0;
//        wgt2[2] = pert[0];
//        wgt2[5] = pert[1];
//    } else {
//        resum = Resum(PointCalc);
//        asym = Asym(PointCalc);
//        wgt2[0] = resum[0];
//        wgt2[1] = resum[1];
//        wgt2[2] = pert[0]-asym[0];
//        wgt2[3] = pert[2];
//        wgt2[4] = pert[3];
//        wgt2[5] = pert[1]-asym[1];
//        wgt2[6] = pert[4];
//    }


    double PointME[3] = {Point[0],Point[3],Point[4]};
    double MEwt = ME(PointME,wgt2);

//    std::cout << Point[0] << "\t" << Point[1] << "\t" << Point[2] << "\t" << resum[0] << std::endl;

    std::vector<Particle*> particles;
    for(size_t i = 0; i < momenta.size(); i++){
        Particle *p = new Particle(PID[i],momenta[i]);
        particles.push_back(p);
    }

    root -> AddData(particles, PSwt*MEwt);


    return MEwt*PSwt;
}

double Process::YMaximum(double q, double qT) {
    double t1 = ECM*ECM;
    double t2 = sqrt(qT*qT+q*q);
    double t3 = 2*ECM*t2;

    return acosh(t1/t3);
}

std::mutex MapLock;

double Process::SearchSudMap(double b,  double Q) {
    auto x = std::make_tuple(b,Q);
    auto it = SudMap.find(x);
    double fx;
    if(it == SudMap.end()) {
        fx = Sudakov(b,Q);
        MapLock.lock();
        SudMap[x] = fx;
        MapLock.unlock();
    } else {
        fx = it->second;
    }
    return fx;
}

double Process::SearchCxFMap(int i, double xin, double mu, int nf) {
    auto x = std::make_tuple(xin,mu,i,nf);
    auto it = CxFMap.find(x);
    double fx;
    if(it == CxFMap.end()) {
        fx = Conv(i,xin,mu,nf);
        CxFMap[x] = fx;
    } else {
        fx = it->second;
    }
    return fx;
}

double Process::pyalem(double Q) {
    double Q2 = Q*Q;
    double aempi=ewAlpha/(3.0*M_PI);
    double rpigg;
    if(Q2 < 2E-6) {
        rpigg = 0;
    } else if(Q2 < 0.09) {
        rpigg=aempi*(13.4916+log(Q2))+0.00835*log(1+Q2);
    } else if(Q2 < 9.0) {
        rpigg=aempi*(16.32+2*log(Q2))+0.00238*log(1+3.927*Q2);
    } else if(Q2 < 1E4) {
        rpigg=aempi*(13.4955+3*log(Q2))+0.00165+0.00299*log(1+Q2);
    } else {
        rpigg=aempi*(13.4955+3.0*log(Q2))+0.00221+0.00293*log(1+Q2);
    }

    return ewAlpha/(1.0-rpigg);
}
