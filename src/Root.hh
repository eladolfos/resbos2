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
#include "TNtuple.h"

#include "Particle.hh"
//#include "Process.hh"

class Process;

// Class definition for the root output
namespace ROOT {
    class RootOutput {
        public:
            RootOutput(std::string filename);
            void AddProcessInfo(Process* p);
            void AddData(std::vector<Particle*> parts, double wgt);
            void CloseROOT();
        private:
            TFile *fOut;
            TTree *tree;
    };

}

#endif
