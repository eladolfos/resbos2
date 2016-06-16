#ifndef ROOT_H
#define ROOT_H

#include "TCanvas.h"
#include "TROOT.h"
#include "TGraphErrors.h"
#include "TH1.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TTree.h"
#include "TFile.h"
#include "TMath.h"
#include "TStyle.h"

#include "settings.h"

class Process;

namespace ROOT {

    TFile * initROOT(std::string filename, Settings *settings);
    void addData(TFile *f, Process *process, Settings *settings);
    void closeROOT(TFile *f);

}

#endif
