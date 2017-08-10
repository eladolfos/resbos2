#ifndef HOPPETINTERFACE_HH
#define HOPPETINTERFACE_HH

#include <mutex>
#include "LHAPDF/LHAPDF.h"

// Header file to contain the interface between the C++ portion of the code, and the fortran of HOPPET

namespace Utility {

    class Hoppet{
        public:
            Hoppet(LHAPDF::PDF *p, double mc, double mb, double mt, int nB);
            double GetConvolution(int pid, double x, double Q, int i, int j = 0, int k = 0);
            std::map<int,double> GetConvolution(double x, double Q, int i, int j = 0, int k = 0);
            void SwitchSet(LHAPDF::PDF *p);
        private:
            static std::mutex hoppetMutex;
    };

}

#endif
