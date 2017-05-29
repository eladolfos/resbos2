#include <functional>
#include "../include/hoppet_v1.h"
#include "HoppetInterface.hh"
#include "Process.hh"
#include "Pdf.hh"

PDF* Instance;
int set;

void LHAsub(const double& x, const double& Q, double *res) {
    Instance -> AXpdfVec(x, Q, res,set);
}

Hoppet::Hoppet(Process *p) {
    double ymax = log(1E8);
    double dy = 0.1;
    double Qmin = 1.3;
    double Qmax = 40000;
    double dlnlnQ = 1.5/(double)p->GetNb(); 
    int nloop = 3;
    int order = -6;
    int factscheme = 1;
    hoppetStartExtended(ymax,dy,Qmin,Qmax,dlnlnQ,nloop,order,factscheme);
    hoppetSetPoleMassVFN(p -> GetMC(), p -> GetMB(), p -> GetMT());
    Instance = p -> pdf;
    set = 0;
    hoppetPreEvolve(Instance -> Alphas(91.18),91.18,3,1,1.3); 
    hoppetCachedEvolve(LHAsub);
    double f[13];
    hoppetEval(0.01,91.18,f);
    for(int i = 0; i < 13; i++) {
        std::cout << f[i] << "  " << Instance -> Apdf(i-6,0.01,91.18)*0.01 << std::endl;
    }
}

void Hoppet::SwitchSet(Process *p, int i) {
    Instance = p -> pdf;
    set = i;
    hoppetPreEvolve(Instance -> Alphas(91.18),91.18,3,1,1.3); 
    hoppetCachedEvolve(LHAsub);
}

std::map<int, double> Hoppet::GetConvolution(double Q, double x, int i, int j, int k) {
    int nloop = 100*i+10*j+k;
    double f[13];
    std::map<int,double> result;
   
    {
        std::lock_guard<std::mutex> lock(hoppetMutex);
        hoppetEvalSplit(x,Q,nloop,-1,f);
    }
    for(int i = 0; i < 13; i++) result[i-6] = f[i];
    return result;
}
