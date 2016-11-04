#include <functional>
#include "../include/hoppet_v1.h"
#include "HoppetInterface.hh"
#include "Process.hh"
#include "Pdf.hh"

PDF* Instance;

void LHAsub(const double& x, const double& Q, double *res) {
    Instance -> AXpdfVec(x, Q, res);
}

void HoppetStart(Process *p) {
    double dy = 0.1;
    int nloop = 3;
    hoppetStart(dy,nloop);
    hoppetSetPoleMassVFN(p -> GetMC(), p -> GetMB(), p -> GetMT());
    Instance = p -> pdf;
    hoppetAssign(LHAsub); 
}

std::map<int, double> GetConvolution(double Q, double x, int i, int j, int k) {
    int nf = Instance -> NFL(Q);
    int nloop = 100*i+10*j+k;
    std::cout << nloop << std::endl;
    double f[13];
    std::map<int,double> result;
    hoppetEvalSplit(x,Q,nloop,nf,f);
    for(int i = 0; i < 13; i++) result[i-6] = f[i];
    return result;
}

double PxPxF(int pid, double x, double Q) {
    std::map<int, double> results = GetConvolution(Q, x, 0, 1, 1);
    return results[pid];
}

double PxPxPxF(int pid, double x, double Q) {
    std::map<int, double> results = GetConvolution(Q, x, 1, 1, 1);
    return results[pid];
}

double P2xF(int pid, double x, double Q) {
    std::map<int, double> results = GetConvolution(Q, x, 0, 0, 2);
    return results[pid];
}

double PxP2xF(int pid, double x, double Q) {
    std::map<int, double> results = GetConvolution(Q, x, 0, 1, 2);
    return results[pid];
}
double P2xPxF(int pid, double x, double Q) {
    std::map<int, double> results = GetConvolution(Q, x, 0, 2, 1);
    return results[pid];
}

double P3xF(int pid, double x, double Q) {
    std::map<int, double> results = GetConvolution(Q, x, 0, 0, 3);
    return results[pid];
}

