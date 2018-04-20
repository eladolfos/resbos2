#include <BAT/BCAux.h>
#include <BAT/BCLog.h>
#include <BAT/BCHistogramFitter.h>

#include <TH1D.h>
#include <TF1.h>
#include <TCanvas.h>

void Fitter(std::vector<double>& parMin, std::vector<double>& parMax) {
    // Open log file
    BCLog::OpenLog("log.txt");
    BCLog::SetLogLevel(BCLog::detail);

    // Set nicer style for drawing than the ROOT default
    BCAux::SetStyle();

    // -----------------------
    // Load data
    // -----------------------
    

    // ----------------------
    // Define fit function with 3 parameters
    // ----------------------
    TF1 f1("f",fptr,&Fit::Evaluate,0,100,npar,"MyFunction","Evaluate");
}
