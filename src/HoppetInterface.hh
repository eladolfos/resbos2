#ifndef HOPPETINTERFACE_HH
#define HOPPETINTERFACE_HH

#include <map>

class Process;

class Hoppet{
    public:
        Hoppet(Process *p);
        std::map<int,double> GetConvolution(double Q, double x, int i, int j, int k);
};

#endif
