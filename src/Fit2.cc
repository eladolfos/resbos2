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
    double Q, Qt, y, eta;


    Q = Point[0];
    Qt = Point[1];
    y = Point[2];
    eta = Point[3]*Qt;

    double x1, x2;

    x1 = Q/ECM*exp(y);
    x2 = Q/ECM/exp(y);

    if(x1 > 1 || x2 > 1) return total;

    total = Zjsudnpt(eta,Q,Qt,x1,x2);

    double HardPart;
    double mu = C2*Q;

    if(scheme == "CFG") {
        HardPart = H(mu);
    } else if(scheme == "CSS") {
        HardPart = 1.0;
    }

    for(int j = 0; j < nModesResum; j++) {
        SetCoupling(Q);
        total[j] = total[j]*coupl*hbarc2/ECM/ECM*2*Qt*HardPart/(2*Qt*Qt);
    }

    return total;

}

std::mutex cfcfDYLock;
std::vector<double> DYTot::Zjsudnpt(double eta, double Q, double Qt, double x1, double x2) {
    double sB = eta/Qt;
    double nonPert = NonPert(sB,Q,x1,x2);

    double sud = sudGrid -> Interpolate(sB,Q);

    std::vector<double> result(4);
    double bessel = BesJ0(eta);
    cfcfDYLock.lock();
    for(int i = 0; i < 4; i++) {
        result[i] = CxfCxf(sB,x1,x2,i)*eta*sud*nonPert*bessel;
    }
    cfcfDYLock.unlock();

    return result;
}

double DYTot::CxfCxf(double b, double x1, double x2, int mode) {
    static double bOld;
    static double d_db, db_d;
    static double u_ub, ub_u;
    if(bOld != b) {
        std::map<int,double> convPart1, convPart2;
        double bs=bStar(b);
        double amu=C3/bs;
        int nfEff = pdf -> NFL(amu);

        bOld = b;
        d_db = db_d = u_ub = ub_u = 0;
        for(int i = 1; i <= nfEff; i++) {
            try{
                convPart1[i] = cxfGrid[i]  ->Interpolate(x1,amu);
                convPart1[-i] = cxfGrid[i+5]->Interpolate(x1,amu);
                convPart2[i] = cxfGrid[i]  ->Interpolate(x2,amu);
                convPart2[-i] = cxfGrid[i+5]->Interpolate(x2,amu);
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
    }

    if(mode == 0) return u_ub+ub_u;
    else if(mode == 1) return u_ub-ub_u;
    else if(mode == 2) return d_db+db_d;
    else if(mode == 3) return d_db-db_d;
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
    Asym = {0.000,3.6524E1,3.7839E1,3.0364E1,2.4223E1,1.9446E1,1.5982E1,1.3299E1,1.1106E1,9.44896};
    theory.resize(dataPt.size());
    YPiece.resize(dataPt.size());
    err.resize(dataPt.size());

    std::vector<double> kFac = {0.0000,0.3456,0.7009,0.8214,0.8882,0.9395,0.9479,0.9964,1.0010,1.0170};
    for(unsigned int i = 0; i < Pert.size(); i++) {
        Pert[i] *= kFac[i];
        YPiece[i] = Pert[i] - Asym[i];
        statError[i] *= dataPt[i]/100.0;
        sysError[i] *= dataPt[i]/100.0;
        corrErr[i] *= dataPt[i]/100.0;
        err[i] = sqrt(pow(statError[i],2)+pow(sysError[i],2));
    }

    SetupProcess(s);
    first = true;
}

void ATLAS::SetupProcess(Settings *s) {
    p -> SetScheme(s -> GetSetting<std::string>("Scheme"));
    p -> Initialize(s);
    p -> fitting = true;
    p -> SetProcessType();
    p -> ABSetup();
    p -> SetPDF(pdf);
    p -> HoppetStart();
    // VEGAS Initialization
    v = new Vegas(6, 123456789, 10, 2000000);
    std::vector<double> low = {0,0,0,0,0,0};
    std::vector<double> high = {1,1,1,1,1,1};
    v->SetRange(low, high);
    // Start thread pool
    if(s -> KeyExisits("nThreads")) p -> StartThreadPool(s->GetSetting<int>("nThreads"));
    else p -> StartThreadPool();
    p -> SetPDFThreaded(s);
    p -> SetiBeam(1);
    p -> SetECM(ecm);
    p -> SetFractN(0.0);
    p -> InitC2xFGrid();
    p -> InitCxFGrid();
    p -> EndThreadPool();
    const int nBins = 10;
    const double bins[nBins+1] = {0,2,4,6,8,10,12,14,16,18,20};
    theoryHist = new TH1D("","",nBins,bins);
    writeHist = false;

    mz = s -> GetSetting<double>("MZ");
    mw = s -> GetSetting<double>("MW");
    double cws = mw*mw/mz/mz;
    double sws = 1 - cws;
    double aem = sqrt(2)*mw*mw*GMU*sws/M_PI;
    double acoupl=2.0*M_PI*aem;
    double zcoupl=M_PI*aem/sws/cws;
    double wcoupl=sqrt(2.0)*mw*mw*GMU/2.0;
    p -> InitSudGrid();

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
}

double ATLAS::CalcChi2() {
    // Function to calculate the Chi^2 of an experiment, including the shifted data from correlated systematic errors
    double chi2 = 0;
    CalcShift();
    for(int i = 0; i < theory.size(); i++) {
        chi2 += pow((theory[i]-dataPt[i]+rk*corrErr[i]*dataPt[i])/err[i],2)+rk*rk;        
        //        std::cout << dataPt[i] << "\t" << theory[i] << "\t" << N*theory[i] << "\t" << err[i] << "\t" << pow((N*theory[i]-dataPt[i])/err[i],2) << std::endl;
    }

    return chi2;
}

void ATLAS::CalcShift() {
    // Funciton to calculate the shift in the data due to systematic errors, from the CTEQ paper (NEEDS TO BE EXTENDED TO MORE THAN ONE VARIABLE!!!)
    A = 1; B = 0;
    for(int i = 0; i < theory.size(); i++) {
        A += corrErr[i]*corrErr[i]*dataPt[i]*dataPt[i]/pow(err[i],2);
        B += corrErr[i]*dataPt[i]*(dataPt[i]-theory[i])/pow(err[i],2);
    }
    rk = B/A;
}

void ATLAS::CalcTheory() {
    if(first) {
        v->VEGAS(GetXSect()); 
        writeHist = true;
        first = false;
        v->init = 1;
    }
    v->itmx = 4;
    v->SetNCalls(1000000);
    v->VEGAS(GetXSect());
    for(int i = 1; i <= theoryHist -> GetNbinsX(); i++) {
        theory[i-1] = theoryHist -> GetBinContent(i);
        std::cout << theory[i-1] << std::endl;
    }
}

std::function<double(double*,double)> ATLAS::GetXSect() {
    auto func = [this](double *x, double wgt){ return XSect(x, wgt); };
    return func;
}

double ATLAS::XSect(double *x, double wgt) {
    std::vector<double> Point(6);
    std::vector<TLorentzVector> momenta;
    double PSwt = ps.Wresph(x,2.5, Point, momenta);
//    Point[5] = tan(M_PI*(x[5]/2.0)/10*1.5;
    Point[5] = 10*(x[5]);
    double wgtB = 10;
    std::vector<double> PointResum = {Point[0], Point[1], Point[2], Point[5]};

    if(2.4 < std::fabs(Point[2])) return 0;
    if(momenta[1].Pt() < 20 || momenta[2].Pt() < 20) return 0;
    if(fabs(momenta[1].Rapidity()) > 2.4 || fabs(momenta[2].Rapidity()) > 2.4) return 0;
    if(PSwt == 0) return 0;
    double wgt2[4];
    std::vector<double> resum = p -> Resum(PointResum); 
    wgt2[0] = resum[0];
    wgt2[1] = resum[1];
    wgt2[2] = resum[2];
    wgt2[3] = resum[3];

    double PointME[3] = {Point[0],Point[3],Point[4]};
    double MEwt = ME(PointME,wgt2)*wgtB;

    if(writeHist) theoryHist -> Fill(Point[1],MEwt*PSwt*wgt/(4));

    return MEwt*PSwt;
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

