#include "Fit2.hh"
#include "Utility.hh"
#include "Process.hh"
#include "ProcessFactory.hh"
#include "HoppetInterface.hh"
#include "Vegas.hh"
#include "Settings.hh"

#include "TMinuit.h"
#include "TGraph.h"

std::mutex testLockResum;
std::vector<double> DYTot::Resum(std::vector<double> Point) {
    std::vector<double> total(nModesResum);
    double Q, Qt, y, sB;


    Q = Point[0];
    Qt = Point[1];
    y = Point[2];
    sB = Point[3];

    double x1, x2;

    x1 = Q/ECM*exp(y);
    x2 = Q/ECM/exp(y);

    if(x1 > 1 || x2 > 1) return total;

    total = Zjsudnpt(sB,Q,Qt,x1,x2);

    double HardPart;
    double mu = C2*Q;

    if(scheme == "CFG") {
        HardPart = H(mu);
    } else if(scheme == "CSS") {
        HardPart = 1.0;
    }

    for(int j = 0; j < nModesResum; j++) {
        SetCoupling(Q);
        total[j] = total[j]*coupl*hbarc2/ECM/ECM*HardPart;
    }

    return total;

}

std::mutex cfcfDYLock;
std::vector<double> DYTot::Zjsudnpt(double sB, double Q, double Qt, double x1, double x2) {
    std::vector<double> result(4,0);
    double eta = sB*Qt;
    double nonPert = NonPert(sB,Q,x1,x2);
    if(nonPert < 1E-16) return result;

    double sud = Sudakov(sB,Q);

    double bessel = BesJ0(eta);
    std::vector<double> cxfcxf = CxfCxf(sB,x1,x2);
//    cfcfDYLock.lock();
//    std::cout << "Sudakov: " << sB << "  " << Q << "  " << sud << std::endl;
//    std::cout << "NonPert: " << sB << "  " << Q << "  " << x1 << "  " << x2 << "  " << nonPert << std::endl;
//    std::cout << "Bessel:  " << sB << "  " << Qt << " " << bessel << std::endl;
    for(int i = 0; i < 4; i++) {
        result[i] = cxfcxf[i]*eta*sud*nonPert*bessel;
//        std::cout << "CxFCxF:  " << sB << "  " << x1 << "  " << x2 << "  " << i << "  " << CxfCxf(sB,x1,x2,i) << std::endl;
//        std::cout << "Total:   " << result[i] << "  " << hbarc2 << "  " << ECM << "  " << result[i]/ECM/ECM*hbarc2*0.5 << std::endl;
    }
//    cfcfDYLock.unlock();

    return result;
}

std::vector<double> DYTot::CxfCxf(double b, double x1, double x2) {
    std::map<int,double> convPart1, convPart2;
    double bs=bStar(b);
    double amu=C3/bs;
    int nfEff = pdf -> NFL(amu);

    double d_db,db_d,u_ub,ub_u;
    for(int i = 1; i <= nfEff; i++) {
        try{
            convPart1[i] = cxfGrid[i]  ->Interpolate(x1,amu)/x1;
            convPart1[-i] = cxfGrid[i+5]->Interpolate(x1,amu)/x1;
            convPart2[i] = cxfGrid[i]  ->Interpolate(x2,amu)/x2;
            convPart2[-i] = cxfGrid[i+5]->Interpolate(x2,amu)/x2;
        } catch(std::runtime_error &error) {
          convPart1[i] = SearchCxFMap(i,x1,amu,nfEff);
          convPart1[-i] = SearchCxFMap(-i,x1,amu,nfEff);
          convPart2[i] = SearchCxFMap(i,x2,amu,nfEff);
          convPart2[-i] = SearchCxFMap(-i,x2,amu,nfEff);
        }
    }

    if(beam == -1) {
        d_db = convPart1[1]*convPart2[1]+convPart1[3]*convPart2[3]+convPart1[5]*convPart2[5];
        db_d = convPart2[-1]*convPart1[-1]+convPart2[-3]*convPart1[-3]+convPart2[-5]*convPart1[-5];
    } else if(beam == 1) {
        d_db = convPart1[1]*convPart2[-1]+convPart1[3]*convPart2[-3]+convPart1[5]*convPart2[-5];
        db_d = convPart2[1]*convPart1[-1]+convPart2[3]*convPart1[-3]+convPart2[5]*convPart1[-5];
        if(fractN != 0) {
            d_db = (1-fractN)*d_db+fractN*(convPart1[1]*convPart2[-2]+convPart1[3]*convPart2[-3]+convPart1[5]*convPart2[-5]);
            db_d = (1-fractN)*db_d+fractN*(convPart2[2]*convPart1[-1]+convPart2[3]*convPart1[-3]+convPart2[5]*convPart1[-5]);
        }
    } else {
        throw std::runtime_error("Process: Invalid beam option");
    }

    if(beam == -1) {
        u_ub = convPart1[2]*convPart2[2]+convPart1[4]*convPart2[4];
        ub_u = convPart2[-2]*convPart1[-2]+convPart2[-4]*convPart1[-4];
    } else if(beam == 1) {
        u_ub = convPart1[2]*convPart2[-2]+convPart1[4]*convPart2[-4];
        ub_u = convPart2[2]*convPart1[-2]+convPart2[4]*convPart1[-4];
        if(fractN != 0) {
            u_ub = (1-fractN)*u_ub+fractN*(convPart1[2]*convPart2[-1]+convPart1[4]*convPart2[-4]);
            ub_u = (1-fractN)*ub_u+fractN*(convPart2[1]*convPart1[-2]+convPart2[4]*convPart1[-4]);
        }
    } else {
        throw std::runtime_error("Process: Invalid beam option");
    }

    std::vector<double> results = {u_ub+ub_u,u_ub-ub_u,d_db+db_d,d_db-db_d};

    return results;
}

std::vector<double> DYTot::Asym(std::vector<double> Point) {
    std::vector<double> asym(nModesResum,0);
    double Q, Qt, y;

    Q = Point[0];
    Qt = Point[1];
    y = Point[2];

    double x1, x2;

    x1 = Q/ECM*exp(y);
    x2 = Q/ECM/exp(y);

    if(x1 > 1 || x2 > 1) {
        return asym;
    }

    double amu = C4*Q;

    asym = GetAsym(x1,x2,amu,Qt,hoppet);
    SetCoupling(Q);
    for(int i = 0; i < nModesResum; i++) asym[i] *= hbarc2*pdf->Alpi(amu)/Qt/ECM/ECM*coupl;
    //if(nModesAsym > 1 && std::abs(asym[1]/asym[0]) < 1E-16) asym[1] = 0; // Set asym[1] to 0 if numerical calculation results in a very small non-zero result
    return asym;
}

std::vector<double> DYTot::GetAsym(double x1, double x2, double amu, double Qt, Hoppet *h){
    double d_db=0,db_d=0,u_ub=0,ub_u=0;
    double dlnQ = 2*log(amu/Qt);
    int nf = pdf->NFL(amu);

    for(int i = 1; i < 6; i = i+2){
        std::vector<double> Convs1 = CalcConvolutionTerms(i, -i, x1, x2, amu,h);
        std::vector<double> Convs2 = CalcConvolutionTerms(-i, i, x1, x2, amu,h);
        d_db += (C11(Convs1)*dlnQ+C10(nf,Convs1));
        db_d += (C11(Convs2)*dlnQ+C10(nf,Convs2));
        if(AOrder > 1) {
            d_db += (C23(Convs1)*pow(dlnQ,3)
                    +C22(nf,Convs1)*pow(dlnQ,2)
                    +C21(nf,Convs1)*dlnQ
                    +C20(nf,Convs1))*pdf->Alpi(amu);
            db_d += (C23(Convs2)*pow(dlnQ,3)
                    +C22(nf,Convs2)*pow(dlnQ,2)
                    +C21(nf,Convs2)*dlnQ
                    +C20(nf,Convs2))*pdf->Alpi(amu);
            if(AOrder > 2) {
                d_db += (C35(Convs1)*pow(dlnQ,5)
                        +C34(nf,Convs1)*pow(dlnQ,4)
                        +C33(nf,Convs1)*pow(dlnQ,3)
                        +C32(nf,Convs1)*pow(dlnQ,2)
                        +C31(nf,Convs1)*dlnQ
                        +C30(nf,Convs1))*pow(pdf->Alpi(amu),2);
                db_d += (C35(Convs2)*pow(dlnQ,5)
                        +C34(nf,Convs2)*pow(dlnQ,4)
                        +C33(nf,Convs2)*pow(dlnQ,3)
                        +C32(nf,Convs2)*pow(dlnQ,2)
                        +C31(nf,Convs2)*dlnQ
                        +C30(nf,Convs2))*pow(pdf->Alpi(amu),2);
            }
        }
    }

    double Asym_2 = d_db+db_d;
    double Asym_3 = d_db-db_d;

    std::vector<double> Asym(4);
    Asym[2] = Asym_2;
    Asym[3] = Asym_3;
    for(int i = 2; i < 5; i = i+2){
        std::vector<double> Convs1 = CalcConvolutionTerms(i, -i, x1, x2, amu, h);
        std::vector<double> Convs2 = CalcConvolutionTerms(-i, i, x1, x2, amu, h);
        u_ub += (C11(Convs1)*dlnQ+C10(nf,Convs1));
        ub_u += (C11(Convs2)*dlnQ+C10(nf,Convs2));
        if(AOrder > 1) {
            u_ub += (C23(Convs1)*pow(dlnQ,3)
                    +C22(nf,Convs1)*pow(dlnQ,2)
                    +C21(nf,Convs1)*dlnQ
                    +C20(nf,Convs1))*pdf->Alpi(amu);
            ub_u += (C23(Convs2)*pow(dlnQ,3)
                    +C22(nf,Convs2)*pow(dlnQ,2)
                    +C21(nf,Convs2)*dlnQ
                    +C20(nf,Convs2))*pdf->Alpi(amu);
            if(AOrder > 2) {
                u_ub += (C35(Convs1)*pow(dlnQ,5)
                        +C34(nf,Convs1)*pow(dlnQ,4)
                        +C33(nf,Convs1)*pow(dlnQ,3)
                        +C32(nf,Convs1)*pow(dlnQ,2)
                        +C31(nf,Convs1)*dlnQ
                        +C30(nf,Convs1))*pow(pdf->Alpi(amu),2);
                ub_u += (C35(Convs2)*pow(dlnQ,5)
                        +C34(nf,Convs2)*pow(dlnQ,4)
                        +C33(nf,Convs2)*pow(dlnQ,3)
                        +C32(nf,Convs2)*pow(dlnQ,2)
                        +C31(nf,Convs2)*dlnQ
                        +C30(nf,Convs2))*pow(pdf->Alpi(amu),2);
            }
        }
    }

    double Asym_0 = u_ub+ub_u;
    double Asym_1 = u_ub-ub_u;

    Asym[0] = Asym_0;
    Asym[1] = Asym_1;

    return Asym;
}

double DYTot::H(const double mu) {
    int nf = pdf -> NFL(mu);
    if(HOrder==0) return 1;
    else if(HOrder==1) return 1+pdf->Alpi(mu)*H1();
    else if(HOrder==2) return 1+pdf->Alpi(mu)*(H1()+pdf->Alpi(mu)*H2(nf));
    else throw std::runtime_error("Process: Invalid HOrder value");
}

double DYTot::H1() {
    return 4.0/3.0*(M_PI*M_PI/2-4);
}

double DYTot::H2(const int nf) {
    return CF*CA*(59*ZETA3/18.0-1535/192.0+215*M_PI*M_PI/216.0-pow(M_PI,4)/240.0)+0.25*CF*CF*(-15*ZETA3+511.0/16.0-67*M_PI*M_PI/12.0+17*pow(M_PI,4)/45.0)
        +CF*nf/864.0*(192*ZETA3+1143-152*M_PI*M_PI);
}

ATLAS *InstanceATLAS;

void fcn2(int &npar, double *deriv, double &f, double par[], int flag) {
    f = 0;
    InstanceATLAS -> SetG(par[0],par[1],par[2]);
    InstanceATLAS -> CalcTheory();
    f = InstanceATLAS -> CalcChi2();
}

void ATLAS::SetG(double g1New, double g2New, double g3New) {
    g1 = g1New; g2 = g2New; g3 = g3New;
    p -> SetG(g1,g2,g3);
}

void Fit(ATLAS *a, Settings *settings) {
    InstanceATLAS = a;
    const int nparm = 3;
    std::vector<std::string> parName;
    std::vector<double> parms, stepSize, min, max;

    std::string gees = settings -> GetSetting<std::string>("g");
    std::stringstream ss(gees);
    double i;
    while( ss >> i) {
        parms.push_back(i);
        if(ss.peek() == ',' || ss.peek() == ' ') ss.ignore();
    }

    std::string gerrors = settings -> GetSetting<std::string>("gerror");
    std::cout << gerrors << std::endl;
    std::stringstream sserror(gerrors);
    double k;
    while( sserror >> k) {
        stepSize.push_back(k);
        if(sserror.peek() == ',' || sserror.peek() == ' ') sserror.ignore();
    }

    for(int iParm = 0; iParm < 3; iParm++) {
        min.push_back(-2.0);
        max.push_back(3.0);
    }

    parName.push_back("g1");
    parName.push_back("g2");
    parName.push_back("g3");

    TMinuit minuit(nparm);
    minuit.SetFCN(fcn2);

    double par[nparm];
    double stepSizeArray[nparm];
    double minVal[nparm];
    double maxVal[nparm];
    std::string parNameArray[nparm];

    std::cout << "Initializing minuit" << std::endl;
    for(int i = 0; i < nparm; i++) {
        par[i] = parms[i];
        stepSizeArray[i] = stepSize[i];
        minVal[i] = min[i];
        maxVal[i] = max[i];
        parNameArray[i] = parName[i]; 
    }

    for(int i = 0; i < nparm; i++) {
        minuit.DefineParameter(i, parName[i].c_str(),
                par[i], stepSizeArray[i], minVal[i], maxVal[i]);
    }

    std::cout << "Fitting..." << std::endl;
    do {
        minuit.Migrad();
        std::cout << minuit.GetStatus() << std::endl;
    } while(minuit.GetStatus() == 4); 

    std::cout << "Fitting complete" << std::endl;
    double output[nparm], err[nparm];

    for(int i = 0; i < nparm; i++) {
        minuit.GetParameter(i, output[i], err[i]);
        std::cout << parName[i] << "\t" << output[i] << " +/- " << err[i] << std::endl;
    }
}

ATLAS::ATLAS(Settings *s) {
    // PDF Initialization
    pdf = new PDF(s);

    p = ProcessFactory::Get() -> CreateProcess("DYTot");

    // Initalize all parts of the class
    ecm = 8000;
    dataPt = {1.429E1,2.969E1,2.994E1,2.598E1,2.169E1,1.813E1,1.520E1,1.287E1,1.094E1,9.405};
    statError = {0.2,0.1,0.1,0.1,0.1,0.1,0.2,0.2,0.2,0.2};
    sysError = {0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1};
    corrErr = {3.5,3.3,3.3,3.3,3.3,3.3,3.3,3.3,3.3,3.3};
    Pert = {0.000,6.9646E1,4.7255E1,3.3370E1,2.4909E1,1.9307E1,1.5298E1,1.2466E1,1.0329E1,8.799E0};
    Asym = {0.000,2.5700E1,3.2333E1,2.7094E1,2.2011E1,1.7994E1,1.4894E1,1.2466E1,1.0611E1,9.022E0};
    theory.resize(dataPt.size());
    YPiece.resize(dataPt.size());
    err.resize(dataPt.size());

    std::vector<double> kFac = {0.0000,0.3456,0.7009,0.8214,0.8882,0.9395,0.9479,0.9964,1.0010,1.0170};
    double errPt[10], dataArray[10];
    for(unsigned int i = 0; i < Pert.size(); i++) {
        Pert[i] *= kFac[i];
        YPiece[i] = Pert[i] - Asym[i];
        statError[i] *= dataPt[i]/100.0;
        sysError[i] *= dataPt[i]/100.0;
        corrErr[i] *= dataPt[i]/100.0;
        err[i] = sqrt(pow(statError[i],2)+pow(sysError[i],2));
        errPt[i] = err[i];
        dataArray[i] = dataPt[i];
        std::cout << YPiece[i] << std::endl;
    }
    int nBins = 10;
    double xVal[10] = {1,3,5,7,9,11,13,15,17,19};
    double xErr[10] = {1,1,1,1,1,1,1,1,1,1};
    dataGraph = new TGraphAsymmErrors(nBins,xVal,dataArray,xErr,xErr,errPt,errPt);
        //exit(-1);

    SetupProcess(s);
    first = true;
}

void outputPlot(Process *p) {
    ofstream outfile("CxfCxf.txt");
    for(int i = 0; i < 3; i++) {
        double y = i;
        for(int j = 0; j < 5000; j++) {
            double b = 0.001*j+0.001;
            double x1 = 90.0/8000.0*exp(y);
            double x2 = 90.0/8000.0*exp(-y);
            double CxfCxf = p -> CxfCxf(b,x1,x2,0) + p -> CxfCxf(b,x1,x2,3);
            outfile << y << "  " << b << "  " << CxfCxf << std::endl;
        }
    }
    exit(-1);
}

void ATLAS::SetupProcess(Settings *s) {
    p -> SetScheme(s -> GetSetting<std::string>("Scheme"));
    p -> Initialize(s);
//    p -> fitting = true;
    p -> SetProcessType();
    p -> ABSetup();
    p -> SetPDF(pdf);
    p -> HoppetStart();
    p -> SetiBeam(1);
    p -> SetECM(ecm);
    p -> SetFractN(0.0);
    //p -> TestConv();
    //exit(-1);
    // Start thread pool
    //if(s -> KeyExisits("nThreads")) p -> StartThreadPool(s->GetSetting<int>("nThreads"));
    //else p -> StartThreadPool();
    //for(int i = 0; i < p -> pdf -> GetNPDFs(); i++) {
    //    p -> SwitchSet(i);
    //    p -> SetPDFThreaded(s);
    //    p -> InitC1xFGrid();
    //    p -> InitC1xP1xFGrid();
    //    p -> InitC1xP2xFGrid();
    //    p -> InitC1xP1xP1xFGrid();
    //    p -> InitC2xP1xFGrid();
    //    p -> InitC2xFGrid();
    //    p -> InitCxFGrid();
    //    p -> EndThreadPool();
    //}
    //exit(-1);
    //outputPlot(p);
    std::string CxfCxfGridFile = "CxfGrids/CGrid_";
    if(p->GetICFlags() == 1) CxfCxfGridFile += "1_0.txt";
    else if(p->GetICFlags() == 6) CxfCxfGridFile += "6.txt";
    p -> LoadCxF(CxfCxfGridFile);
    std::string C2xfC2xfGridFile = "CxfGrids/C2Grid_";
    if(p->GetICFlags() == 1) C2xfC2xfGridFile += "1_0.txt";
    else if(p->GetICFlags() == 6) C2xfC2xfGridFile += "6.txt";
    p -> LoadC2xF(C2xfC2xfGridFile);
    std::string C2xP1xfC2xP1xfGridFile = "CxfGrids/C2P1Grid_0.txt";
    p -> LoadC2xP1xF(C2xP1xfC2xP1xfGridFile);
    p -> LoadC1xF("CxfGrids/C1Grid_1_0.txt");
    p -> LoadC1xP1xF("CxfGrids/C1P1Grid_0.txt");
    p -> LoadC1xP2xF("CxfGrids/C1P2Grid_0.txt");
    p -> LoadC1xP1xP1xF("CxfGrids/C1P1P1Grid_0.txt");
    p -> testAsym();
    const int nBins = 43;
    const double bins[nBins+1] = { 0,   2, 4,   6, 8,10,12,14,16,18,
                                  20,22.5,25,27.5,30,33,36,39,42,45,
                                  48,  51,54,  57,61,65,70,75,80,85,
                                  95, 105,125,150,175,200,250,300,350,400,
                                  470,550,650,900};
    const int nBinsPhiStar = 36;
    const double binsPhiStar[nBinsPhiStar+1] = {0.000,0.004,0.008,0.012,0.016,0.020,0.024,0.029,0.034,0.039,
                                                0.045,0.051,0.057,0.064,0.072,0.081,0.091,0.102,0.114,0.128,
                                                0.145,0.165,0.189,0.219,0.258,0.312,0.391,0.524,0.695,0.918,
                                                1.153,1.496,1.947,2.522,3.277,  5.0, 10.0};
    outputFile = new TFile("results.root","RECREATE");
    theoryHist = new TH1D("","",nBins,bins);
    phiStarHist = new TH1D("","",nBinsPhiStar,binsPhiStar);
    bHist = new TH1D("","",1000,0,1.5);
    qtHist = new TH1D("","",200,0,20);
    QHist = new TH1D("","",1000,66,116);
    phiHist = new TH1D("","",1000,0,2*M_PI);
    thetaHist = new TH1D("","",1000,0,2*M_PI);
    yHist = new TH1D("","",1000,-2.4,2.4);
    events = new TTree("Events","events");
    events -> Branch("nwgts",&nwgts,"nwgts/I");
    events -> Branch("electron","TLorentzVector",&em,32000,-1); 
    events -> Branch("positron","TLorentzVector",&ep,32000,-1); 
    events -> Branch("Z","TLorentzVector",&Z,32000,-1); 
    //events -> Branch("wgts",rewgts,"wgts[nwgt]/F");
    writeHist = false;

    mz = s -> GetSetting<double>("MZ");
    mw = s -> GetSetting<double>("MW");
    double cws = mw*mw/mz/mz;
    double sws = 1 - cws;
    double aem = sqrt(2.0)*mw*mw*GMU*sws/M_PI;
    double acoupl=2.0*M_PI*aem;
    double zcoupl=M_PI*aem/sws/cws;
    double wcoupl=sqrt(2.0)*mw*mw*GMU/2.0;
    //p -> InitSudGrid();

    ps.SetECM(ecm);
    ps.SetNPrimaryPart(2);
    ps.SetIMonte(2);
    ps.SetIQt(0);
    std::vector<double> Mass = {mz,0,0};
    ps.SetMass(Mass);
    ps.SetQRange(s -> GetSetting<double>("Qmin"), s -> GetSetting<double>("Qmax"));
    ps.SetQtRange(s -> GetSetting<double>("Qtmin"), 20.0);
    double sw2_eff=1-mw*mw/(mz*mz);
    double gvu=2*(0.5)-4*2.0/3.0*sw2_eff;
    double gvd=2*(-0.5)-4*(-1.0/3.0)*sw2_eff;
    double gvl=2*(-0.5)-4*(-1.0)*sw2_eff;
    double gau=-1;
    double gad=1.0;
    double gal=1.0;
    gvu=gvu/2.0; 
    gvd=gvd/2.0;
    gvl=gvl/2.0;
    gau=gau/2.0;
    gad=gad/2.0;
    gal=gal/2.0;

    double FAC = sqrt(zcoupl);
    double FAC_A = sqrt(2.0*acoupl)/2.0;

    double EL_Z = (gvl-gal)*FAC/2.0;
    double ER_Z = (gvl+gal)*FAC/2.0;

    double QL_Z1 = (gvu-gau)*FAC/2.0; 
    double QR_Z1 = (gvu+gau)*FAC/2.0;
    double QL_Z2 = (gvd-gad)*FAC/2.0;
    double QR_Z2 = (gvd+gad)*FAC/2.0;

    double QL_A1 = (2.0/3.0)*FAC_A;
    double QR_A1 = (2.0/3.0)*FAC_A;
    double QL_A2 = (-1.0/3.0)*FAC_A;
    double QR_A2 = (-1.0/3.0)*FAC_A;
    double EL_A = -1.0*FAC_A;
    double ER_A = -1.0*FAC_A;

    // 0 corresponds to up-type quarks, 1 corresponds to down-type quarks
    CAA_E[0] = ( QL_A1*QL_A1 + QR_A1*QR_A1 )*( EL_A*EL_A + ER_A*ER_A ); 
    CAA_O[0] = ( QL_A1*QL_A1 - QR_A1*QR_A1 )*( EL_A*EL_A - ER_A*ER_A );
    CZZ_E[0] = ( QL_Z1*QL_Z1 + QR_Z1*QR_Z1 )*( EL_Z*EL_Z + ER_Z*ER_Z );
    CZZ_O[0] = ( QL_Z1*QL_Z1 - QR_Z1*QR_Z1 )*( EL_Z*EL_Z - ER_Z*ER_Z );
    CZA_E[0] = ( QL_Z1*QL_A1 + QR_Z1*QR_A1 )*( EL_Z*EL_A + ER_Z*ER_A );
    CZA_O[0] = ( QL_Z1*QL_A1 - QR_Z1*QR_A1 )*( EL_Z*EL_A - ER_Z*ER_A );
    CAA_E[1] = ( QL_A2*QL_A2 + QR_A2*QR_A2 )*( EL_A*EL_A + ER_A*ER_A );
    CAA_O[1] = ( QL_A2*QL_A2 - QR_A2*QR_A2 )*( EL_A*EL_A - ER_A*ER_A );
    CZZ_E[1] = ( QL_Z2*QL_Z2 + QR_Z2*QR_Z2 )*( EL_Z*EL_Z + ER_Z*ER_Z );
    CZZ_O[1] = ( QL_Z2*QL_Z2 - QR_Z2*QR_Z2 )*( EL_Z*EL_Z - ER_Z*ER_Z );
    CZA_E[1] = ( QL_Z2*QL_A2 + QR_Z2*QR_A2 )*( EL_Z*EL_A + ER_Z*ER_A );
    CZA_O[1] = ( QL_Z2*QL_A2 - QR_Z2*QR_A2 )*( EL_Z*EL_A - ER_Z*ER_A );

    // VEGAS Initialization
    v = new Vegas(5, 1234, 30, 100000);
    //std::vector<double> low = {0,0,0,0,0,0};
    //std::vector<double> high = {1,1,1,1,1,1};
    std::vector<double> low = {0,0,0,0,0};
    std::vector<double> high = {1,1,1,1,1};
    first = true;
    v->SetRange(low, high);
}

double ATLAS::CalcChi2() {
    // Function to calculate the Chi^2 of an experiment, including the shifted data from correlated systematic errors
    double chi2 = 0;
    CalcShift();
    for(int i = 0; i < theory.size(); i++) {
        chi2 += pow((theory[i]-dataPt[i]+rk*corrErr[i]*dataPt[i])/sqrt(pow(err[i],2)+pow(theory[i]*0.05,2)),2)+rk*rk;        
        //        std::cout << dataPt[i] << "\t" << theory[i] << "\t" << N*theory[i] << "\t" << err[i] << "\t" << pow((N*theory[i]-dataPt[i])/err[i],2) << std::endl;
    }

    std::cout << chi2 << "  " << rk << "  " << g1 << "  " << g2 << "  " << g3 << std::endl;
    return chi2;
}

void ATLAS::CalcShift() {
    // Funciton to calculate the shift in the data due to systematic errors, from the CTEQ paper (NEEDS TO BE EXTENDED TO MORE THAN ONE VARIABLE!!!)
    A = 1; B = 0;
    for(int i = 0; i < theory.size(); i++) {
        A += corrErr[i]*corrErr[i]*dataPt[i]*dataPt[i]/(pow(err[i],2)+pow(theory[i]*0.05,2));
        B += corrErr[i]*dataPt[i]*(dataPt[i]-theory[i])/(pow(err[i],2)+pow(theory[i]*0.05,2));
    }
    rk = B/A;
}

void ATLAS::CalcTheory() {
    std::cout << std::setprecision(2) << std::fixed;

    if(first) {
        v->VEGAS(GetXSect()); 
        writeHist = true;
        first = false;
        v->init = 1;
        v->itmx = 20;
        v->SetNCalls(200000);
    }
    v->VEGAS(GetXSect());
    for(int i = 1; i <= theoryHist -> GetNbinsX(); i++) {
    //    theory[i-1] = theoryHist -> GetBinContent(i) + YPiece[i-1];
        std::cout << theoryHist -> GetBinCenter(i) << "  " << theoryHist -> GetBinContent(i) << std::endl; //"  " << dataPt[i-1] << std::endl;
    }
    //theoryHist -> Reset("ices");
    TCanvas *c7 = new TCanvas();
    theoryHist -> Draw();
    dataGraph -> Draw("Psame");
    c7 -> SaveAs("theoryHist.eps");
    TCanvas *c = new TCanvas();
    bHist -> Draw();
    c -> SaveAs("bHist.eps");
    TCanvas *c2 = new TCanvas();
    qtHist -> Draw();
    c2 -> SaveAs("qtHist.eps");
    TCanvas *c3 = new TCanvas();
    QHist -> Draw();
    c3 -> SaveAs("QHist.eps");
    TCanvas *c4 = new TCanvas();
    phiHist -> Draw();
    c4 -> SaveAs("phiHist.eps");
    TCanvas *c5 = new TCanvas();
    thetaHist -> Draw();
    c5 -> SaveAs("thetaHist.eps");
    TCanvas *c6 = new TCanvas();
    yHist -> Draw();
    c6 -> SaveAs("yHist.eps");
    outputFile -> Write();
    outputFile -> Close();
    exit(1);
}

std::function<double(double*,double)> ATLAS::GetXSect() {
    auto func = [this](double *x, double wgt){ return XSect(x, wgt); };
    return func;
}

double ATLAS::XSect(double *x, double wgt) {
    std::vector<double> Point(6);
    std::vector<TLorentzVector> momenta;
    double PSwt = ps.Wresph(x,2.5, Point, momenta);
    //double z = 7.5;
    //double LW = LambertW((-1+x[5])/exp(1));
    //Point[5] = (-1-LW)/z;
    //double wgtB = -LW/((-1+x[5])*z*(1+LW));
    //Point[5] = 2*x[5]+1E-6;
    //double wgtB = 2;
    double wgtB = 1;
    //std::vector<double> PointResum = {Point[0], Point[1], Point[2], Point[5]};
    std::vector<double> PointResum = {Point[0], Point[1], Point[2]};

    if(Point[1] < 1) return 0;
    if(2.4 < std::fabs(Point[2])) return 0;
    if(momenta[1].Pt() < 20 || momenta[2].Pt() < 20) return 0;
    if(fabs(momenta[1].Rapidity()) > 2.4 || fabs(momenta[2].Rapidity()) > 2.4) return 0;
    if(PSwt == 0) return 0;
    double wgt2[4];
    //std::vector<double> resum = p -> Resum(PointResum); 
    std::vector<double> resum = p -> Asym(PointResum);
    wgt2[0] = resum[0];
    wgt2[1] = resum[1];
    wgt2[2] = resum[2];
    wgt2[3] = resum[3];

    double PointME[3] = {Point[0],Point[3],Point[4]};
    double MEwt = ME(PointME,wgt2);
    if(PSwt*MEwt*wgt*wgtB/8 > 1E2) {
        testLockResum.lock();
        std::cout << std::scientific;
        std::cout << "PS Point: " << Point[0] << "  " << Point[1] << "  " << Point[2] << "  " << Point[3] << "  " << Point[4] << "  " << Point[5] << std::endl;
        std::cout << "weights: " << PSwt << "  " << MEwt << "  " << wgt2[0] << "  " << wgt2[1] << "  " << wgt2[3] << std::endl;
        std::cout << std::fixed;
        testLockResum.unlock();
    }

    if(writeHist) {
        //em = &momenta[1]; ep = &momenta[2]; Z = &momenta[0];
        //rewgts[0] = MEwt*PSwt*wgt*wgtB;
        //events -> Fill();
        theoryHist -> Fill(Point[1],MEwt*PSwt*wgt*wgtB/(20)/2);
        bHist -> Fill(Point[5],MEwt*PSwt*wgt*wgtB/20/bHist->GetBinWidth(bHist->FindBin(Point[5])));
        qtHist -> Fill(Point[1],MEwt*PSwt*wgt*wgtB/20/qtHist->GetBinWidth(qtHist->FindBin(Point[1])));
        QHist -> Fill(Point[0],MEwt*PSwt*wgt*wgtB/20/QHist->GetBinWidth(QHist->FindBin(Point[0])));
        phiHist -> Fill(Point[4],MEwt*PSwt*wgt*wgtB/20/phiHist->GetBinWidth(phiHist->FindBin(Point[4])));
        thetaHist -> Fill(Point[3],MEwt*PSwt*wgt*wgtB/20/thetaHist->GetBinWidth(thetaHist->FindBin(Point[3])));
        yHist -> Fill(Point[2],MEwt*PSwt*wgt*wgtB/20/yHist->GetBinWidth(yHist->FindBin(Point[2])));
    }

    return MEwt*PSwt*wgtB;
}

double ATLAS::ME(double *point, double *wgts) {
    const double EW_ALFA = 1.0/137.0359895;
    double Q_V = point[0], gamZ = 2.5;
    double Propagator = pow(Q_V*Q_V-mz*mz,2)+pow(Q_V,4)*pow(gamZ/mz,2);

    double ZZ_PROP = pow(Q_V,4)/Propagator;
    double AA_PROP = 1.0;
    double ZA_PROP = Q_V*Q_V*(Q_V*Q_V-mz*mz)/Propagator;

    double ALFA_Q2 = 1.0/132.3572536;
    ZA_PROP = ZA_PROP*(ALFA_Q2/EW_ALFA);
    AA_PROP = AA_PROP*pow(ALFA_Q2/EW_ALFA,2);

    double SigS[2] = {wgts[0],wgts[2]};
    double SigA[2] = {wgts[1],wgts[3]};
    double the_sta = point[1];

    double ANGFUNC_ODD[2], ANGFUNC_EVEN[2];
    ANGFUNC_EVEN[0] = (1.0 + pow(cos(the_sta),2))*(SigS[0]);
    ANGFUNC_ODD[0] = (2.0*cos(the_sta))*(SigA[0]);
    ANGFUNC_EVEN[1] = (1.0 + pow(cos(the_sta),2))*(SigS[1]);
    ANGFUNC_ODD[1] = (2.0*cos(the_sta))*(SigA[1]);

    double COEFF_EVEN[2];
    COEFF_EVEN[0] = AA_PROP*CAA_E[0] + 2.0*ZA_PROP*CZA_E[0] + ZZ_PROP*CZZ_E[0];
    COEFF_EVEN[1] = AA_PROP*CAA_E[1] + 2.0*ZA_PROP*CZA_E[1] + ZZ_PROP*CZZ_E[1];
    double COEFF_ODD[2];
    COEFF_ODD[0] = AA_PROP*CAA_O[0] + 2.0*ZA_PROP*CZA_O[0] + ZZ_PROP*CZZ_O[0];
    COEFF_ODD[1] = AA_PROP*CAA_O[1] + 2.0*ZA_PROP*CZA_O[1] + ZZ_PROP*CZZ_O[1];

    double FACTOR=2.0*(M_PI/3.0)*(4.0*2.0);

    return FACTOR*(( COEFF_EVEN[0]*ANGFUNC_EVEN[0] + COEFF_ODD[0]*ANGFUNC_ODD[0])+
            ( COEFF_EVEN[1]*ANGFUNC_EVEN[1] + COEFF_ODD[1]*ANGFUNC_ODD[1]));
}

