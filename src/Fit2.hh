#ifndef FIT2_HH
#define FIT2_HH

#include <vector>
#include <algorithm>
#include <cmath>
#include <map>
#include <iostream>
#include <iterator>
#include <fstream>
#include <sstream>
#include <cstdlib>

#include "TH1.h"
#include "TCanvas.h"
#include "PhaseSpace.hh"
#include "TGraphAsymmErrors.h"
#include "TTree.h"

class Process;
class PDF;
class Settings;
class ATLAS;
class Vegas;

void Fit(ATLAS*,Settings*);

class ATLAS {
    public:
        ATLAS(Settings *s); 
        double CalcChi2();
        void CalcTheory();
        void SetG(double g1New, double g2New, double g3New);
        inline void SetNorm(double Norm) { N = Norm; };
        void SetupProcess(Settings *s);
        std::function<double(double*,double)> GetXSect();
    private:
        Vegas *v;
        PhaseSpace ps;
        double XSect(double *x, double wgt);
        void CalcShift();
        std::vector<double> Qmin, Qmax, pT, dataPt, statError, sysError, err, Pert, theory, corrErr, Asym, YPiece;
        std::map<double,double> CxfCxf, PertSud;
        double ecm;
        double g1, g2, g3, N, Q0;
        double A, B, rk, mz, mw;
        int AOrder, BOrder, COrder, HOrder;
        PDF *pdf;
        Process *p;
        Settings *s;
        bool first, writeHist;
        TFile *outputFile;
        TH1D *theoryHist, *bHist, *qtHist, *QHist, *phiHist, *thetaHist, *yHist, *phiStarHist;
        TGraphAsymmErrors* dataGraph;
        TTree *events;
        TLorentzVector *em, *ep, *Z;
        static const int kMaxWeights = 58;
        int nwgts;
        double rewgts[kMaxWeights];
        double ME(double*,double*);
        const double GMU=1.1663787E-5;
        double CAA_E[2], CAA_O[2];
        double CZA_E[2], CZA_O[2];
        double CZZ_E[2], CZZ_O[2];
};

void FitATLAS(const int nparm, Settings *s, std::vector<double> parms, std::vector<double> step,
        std::vector<double> min, std::vector<double> max, std::vector<std::string> parmName);

#endif
