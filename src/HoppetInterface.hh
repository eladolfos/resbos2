#ifndef HOPPETINTERFACE_HH
#define HOPPETINTERFACE_HH

#include <vector>

class Process;

void HoppetStart(Process *p);
std::vector<double> GetConvolution(int i, int j, int k, double Q, double x);

#endif
