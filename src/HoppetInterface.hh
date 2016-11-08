#ifndef HOPPETINTERFACE_HH
#define HOPPETINTERFACE_HH

#include <map>

class Process;

void HoppetStart(Process *p);
std::map<int,double> GetConvolution(double Q, double x, int i, int j, int k);

#endif
