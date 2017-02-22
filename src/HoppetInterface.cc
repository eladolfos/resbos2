#include <functional>
#include "../include/hoppet_v1.h"
#include "HoppetInterface.hh"
#include "Process.hh"
#include "Pdf.hh"

PDF* Instance;

void LHAsub(const double& x, const double& Q, double *res) {
    Instance -> AXpdfVec(x, Q, res);
}

// Setup Hoppet based on the input parameters needed
void HoppetStart(Process *p) {
    double ymax = log(1E8);
    double dy = 0.1;
    double Qmin = 1.3;
    double Qmax = 40000;
    double dlnlnQ = 1.5/(double)p->GetNb(); 
    int nloop = 3;
    int order = 6;
    int factscheme = 1;
    hoppetStartExtended(ymax,dy,Qmin,Qmax,dlnlnQ,nloop,order,factscheme);
    hoppetSetPoleMassVFN(p -> GetMC(), p -> GetMB(), p -> GetMT());
    Instance = p -> pdf;
    hoppetAssign(LHAsub); 
}

// Function to get the convolution results for all parton flavors
std::map<int, double> GetConvolution(double Q, double x, int i, int j, int k) {
    int nf = Instance -> NFL(Q);
    int nloop = 100*i+10*j+k;
    double f[13];
    std::map<int,double> result;
    hoppetEvalSplit(x,Q,nloop,nf,f);
    for(int i = 0; i < 13; i++) result[i-6] = f[i];
    return result;
}
