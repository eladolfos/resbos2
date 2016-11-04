#ifndef HOPPETINTERFACE_HH
#define HOPPETINTERFACE_HH

#include <map>

class Process;

void HoppetStart(Process *p);
std::map<int,double> GetConvolution(double Q, double x, int i, int j, int k);
double PxPxF(int pid, double x, double Q);
double PxPxPxF(int pid, double x, double Q);
double P2xF(int pid, double x, double Q);
double PxP2xF(int pid, double x, double Q);
double P2xPxF(int pid, double x, double Q);
double P3xF(int pid, double x, double Q);

#endif
