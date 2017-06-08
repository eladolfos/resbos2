#ifndef PDF_H
#define PDF_H

#include <cmath>
#include <mutex>

#include "LHAPDF/LHAPDF.h"
#include "LHAPDF/AlphaS.h"

class Settings;

namespace Utility {

    // Class for interfacing to LHAPDF, and ensuring thread safety
    class PDF{
        public:
            PDF(Settings *s);
            double Alphas(double Q);
            double Alpi(double Q) {return Alphas(Q)/M_PI;};
            double Apdf(int pid, double x, double Q);
            int NF(double Q);
        private:
            LHAPDF::PDF* pdf;
            std::vector<LHAPDF::PDF*> pdfSet;
            LHAPDF::AlphaS_ODE as;
            std::mutex alphasMutex, pdfMutex, nfMutex;
    };
}

#endif
