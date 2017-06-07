#ifndef HOPPETINTERFACE_HH
#define HOPPETINTERFACE_HH

#include <mutex>
#include "LHAPDF/LHAPDF.h"

namespace HOPPET {

LHAPDF::PDF* Instance;

class Hoppet{
    public:
        Hoppet(LHAPDF::PDF *p, double mc, double mb, double mt, int nB);
        std::map<int,double> GetConvolution(double Q, double x, int i, int j, int k);
        void SwitchSet(LHAPDF::PDF *p);
    private:
        std::mutex hoppetMutex;

};

}

#endif
