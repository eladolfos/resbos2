#ifndef FIT_HH
#define FIT_HH

#include <vector>
#include <algorithm>
#include <cmath>
#include <map>
#include <iostream>
#include <iterator>
#include <fstream>
#include <sstream>
#include <cstdlib>

#include "TMinuit.h"
#include "TGraph.h"

class Process;
class PDF;

class Experiment {
    public:
        Experiment(std::string name, int A, int B, int C, int H, PDF *pdfIn); 
        void CalcChi2();
        void CalcTheory();
        inline void SetG(double g1New, double g2New, double g3New) { g1 = g1New; g2 = g2New; g3 = g3New; };
        inline void SetNorm(double Norm) { N = Norm; };
        inline double GetChi2() { return chi2; };
        inline double GetID() { return id; };
        void SetupProcess();

    private:
        int id;
        std::vector<double> Qmin, Qmax, pT, dataPt, statError, sysError, err, yk, theory;
        std::map<double,std::vector<double>> EvalPoints;
        std::map<double,double> CxfCxf, PertSud;
        std::map<std::vector<double>,double> yPiece;
        double frac_n, ecm, yPz;
        double chi2, g1, g2, g3, N, Q0;
        int iBeam, AOrder, BOrder, COrder, HOrder;
        PDF *pdf;
        Process *p;
};

void FitNonPert(const int nparm, std::vector<std::string> expNames, int A, int B, int C, int H, PDF *pdfIn, std::vector<double> parms, std::vector<double> step,
        std::vector<double> min, std::vector<double> max, std::vector<std::string> parmName);

#endif
