#ifndef PDF_H
#define PDF_H

#include <cmath>
#include <mutex>

#include "LHAPDF/LHAPDF.h"
#include "LHAPDF/AlphaS.h"

namespace IO {
    class Settings;
}

namespace Utility {

    // Class for interfacing to LHAPDF, and ensuring thread safety
    class PDF{
        public:
            PDF(const IO::Settings &s);
            PDF(std::string pdfName, int iSet, const IO::Settings &s);
            double Alphas(double Q);
            double Alpi(double Q) {return Alphas(Q)/M_PI;};
            double Apdf(int pid, double x, double Q);
            int NF(double Q);
            LHAPDF::PDF* GetPDF() const {return pdf;}
            LHAPDF::PDF* GetPDF(int i) const {return pdfSet[i];}
            int nPDFs() const {return set.size();}
            LHAPDF::PDFUncertainty Uncertainty(std::vector<double>,double);
        private:
            LHAPDF::PDF* pdf;
            LHAPDF::PDFSet set;
            std::vector<LHAPDF::PDF*> pdfSet;
            LHAPDF::AlphaS_ODE as;
            std::mutex alphasMutex, pdfMutex, nfMutex;
    };
}

#endif
