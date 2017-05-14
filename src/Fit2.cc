#include "Fit2.hh"
#include "Utility.hh"
#include "Process.hh"
#include "ProcessFactory.hh"
#include "HoppetInterface.hh"
#include "Vegas.hh"

#include "TMinuit.h"
#include "TGraph.h"

ATLAS::ATLAS(Settings *s) {
    // PDF Initialization
    pdf = new PDF(s);

    p = ProcessFactory::Get() -> CreateProcess("ATLAS");

    // Initalize all parts of the class
    ecm = 8000;
    dataPt = {1.429E1,2.969E1,2.994E1,2.598E1,2.169E1,1.813E1,1.520E1,1.287E1,1.094E1,9.405};
    statError = {0.2,0.1,0.1,0.1,0.1,0.1,0.2,0.2,0.2,0.2};
    sysError = {0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1};
    corrErr = {3.5,3.3,3.3,3.3,3.3,3.3,3.3,3.3,3.3,3.3};
    Pert = {0.000,1.3581E2,9.7111E1,6.7023E1,4.9754E1,3.8228E1,3.0599E1,2.5228E1,2.0729E1,1.71819E1};
    Asym = { };
    theory.resize(dataPt.size());

    std::vector<double> kFac = {0.0000,0.3456,0.7009,0.8214,0.8882,0.9395,0.9479,0.9964,1.0010,1.0170};
    for(unsigned int i = 0; i < Pert.size(); i++) {
        Pert[i] *= kFac[i];
        statError[i] *= dataPt[i]/100.0;
        sysError[i] *= dataPt[i]/100.0;
        corrErr[i] *= dataPt[i]/100.0;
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
}

void ATLAS::CalcChi2() {
    // Function to calculate the Chi^2 of an experiment, including the shifted data from correlated systematic errors
    chi2 = 0;
    CalcShift();
    for(int i = 0; i < theory.size(); i++) {
        chi2 += pow((theory[i]-dataPt[i]+rk*corrErr[i]*dataPt[i])/err[i],2)+rk*rk;        
        //        std::cout << dataPt[i] << "\t" << theory[i] << "\t" << N*theory[i] << "\t" << err[i] << "\t" << pow((N*theory[i]-dataPt[i])/err[i],2) << std::endl;
    }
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
        // VEGAS Initialization
        static Vegas v(6, s -> GetSetting<int>("iseed"), s -> GetSetting<int>("itmax1"), s -> GetSetting<int>("ncall1"));
        if(first) {
            v.SetRange(p -> GetRangeLow(s), p -> GetRangeHigh(s));
            v.VEGAS(GetXSect()); 
            writeHist = true;
            v.init = 1;
        }
        v.itmx = s -> GetSetting<int>("itmax2");
        v.SetNCalls(s -> GetSetting<int>("ncall2"));
        v.VEGAS(GetXSect());
}

std::function<double(double*,double)> ATLAS::GetXSect() {
    auto func = [this](double *x, double wgt){ return XSect(x, wgt); };
    return func;
}

double ATLAS::XSect(double *x, double wgt) {
    std::vector<double> Point;
    std::vector<TLorentzVector> momenta;
    double PSwt = ps.Wresph(x,2.5, Point, momenta);

    if(2.4 < std::fabs(Point[2])) return 0;
    if(momenta[1].Pt() < 20 || momenta[2].Pt() < 20) return 0;
    if(fabs(momenta[1].Rapidity()) > 2.4 || fabs(momenta[2].Rapidity()) > 2.4) return 0;
    if(PSwt == 0) return 0;
    double wgt2[2];
    std::vector<double> resum = p -> Resum(Point); 
    wgt2[0] = resum[0];
    wgt2[1] = resum[1];

    double PointME[3] = {Point[0],Point[3],Point[4]};
    double MEwt = ME(PointME,wgt2);

    return MEwt*PSwt;
}

double ATLAS::ME(double *point, double *wgts) {

}

