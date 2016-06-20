#ifndef PDF_H
#define PDF_H

#include <cmath>

#include "LHAPDF/LHAPDF.h"
#include "LHAPDF/AlphaS.h"

extern "C" {
    void setct14_(const char* file);
    void ct14getpars_(double& xmin, double& qini, double& qmax, double& nloops, double& nf);
    double ct14alphas_(double& q);
    double partonx12_(int& pid, double& x, double& q);
}

class Settings;

class PDF{
    public:
        PDF(Settings *s);
        PDF(std::string pdfName);
        double Alphas(double Q);
        double Alpi(double Q) {return Alphas(Q)/M_PI;};
        double Apdf(int pid, double x, double Q);
        int NFL(double Q);
        void InitPDF(Settings* settings);
    private:
        void InitLHAPDF(int iPDF);
        void InitLHAPDF(std::string pdfName);
        void InitCTPDF(int iPDF, std::string file);
        void InitC2PDF(std::string file) {return;};
        int pdfType;
        LHAPDF::PDF* pdf;
		LHAPDF::AlphaS_ODE as;

        double xmin, qini, qmax, nloops, nf;
};

#endif
