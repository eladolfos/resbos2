#ifndef HOPPETINTERFACE_HH
#define HOPPETINTERFACE_HH

#include <mutex>
#include "LHAPDF/LHAPDF.h"

// Header file to contain the interface between the C++ portion of the code, and the fortran of HOPPET

namespace Utility {

    // Need a global instance of the pdf in order to initialize Hoppet correctly. Put in the namespace to avoid
    // issues in other parts of the code
    LHAPDF::PDF* Instance;

    class Hoppet{
        public:
            Hoppet(LHAPDF::PDF *p, double mc, double mb, double mt, int nB);
            std::map<int,double> GetConvolution(double Q, double x, int i, int j = 0, int k = 0);
            void SwitchSet(LHAPDF::PDF *p);
        private:
            std::mutex hoppetMutex;

    };

}

#endif
