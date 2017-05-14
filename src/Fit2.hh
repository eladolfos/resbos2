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
#include "PhaseSpace.hh"

class Process;
class PDF;
class Settings;

class ATLAS {
    public:
        ATLAS(Settings *s); 
        void CalcChi2();
        void CalcTheory();
        void SetG(double g1New, double g2New, double g3New);
        inline void SetNorm(double Norm) { N = Norm; };
        inline double GetChi2() { return chi2; };
        void SetupProcess(Settings *s);
        std::function<double(double*,double)> GetXSect();
    private:
        PhaseSpace ps;
        double XSect(double *x, double wgt);
        void CalcShift();
        std::vector<double> Qmin, Qmax, pT, dataPt, statError, sysError, err, Pert, theory, corrErr, Asym;
        std::map<double,double> CxfCxf, PertSud;
        double ecm;
        double chi2, g1, g2, g3, N, Q0;
        double A, B, rk;
        int AOrder, BOrder, COrder, HOrder;
        PDF *pdf;
        Process *p;
        Settings *s;
        bool first, writeHist;
        TH1D *theoryHist;
        double ME(double*,double*);
};

void FitATLAS(const int nparm, Settings *s, std::vector<double> parms, std::vector<double> step,
        std::vector<double> min, std::vector<double> max, std::vector<std::string> parmName);

#endif
