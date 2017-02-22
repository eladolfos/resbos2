#ifndef PDF_H
#define PDF_H

#include <cmath>

#include "LHAPDF/LHAPDF.h"
#include "LHAPDF/AlphaS.h"

// External functions written in fortran from the CT14 standalone code
extern "C" {
    void setct14_(const char* file);
    void ct14getpars_(double& xmin, double& qini, double& qmax, double& nloops, double& nf);
    double ct14alphas_(double& q);
    double partonx12_(int& pid, double& x, double& q);
}

class Settings;

// PDF class to interface to the main code, to allow many different options for calling PDFs
class PDF{
    public:
		PDF();
        PDF(Settings *s);
        double Alphas(double Q);
        double Alphas(double Q, int Set);
        double Alpi(double Q) {return Alphas(Q)/M_PI;};
        double Alpi(double Q, int Set) {return Alphas(Q,Set)/M_PI;};
        double Apdf(int pid, double x, double Q);
        std::vector<double> ApdfSet(int pid, double x, double Q);
        int NFL(double Q);
        void InitPDF(Settings* settings);
        int GetNPDFs() {if(pdfType < 3) return 1; else return pdfSet.size();};
        void AXpdfVec(const double &x, const double &Q, double *res);
    private:
        void InitLHAPDF(std::string pdfName, int Set);
        void InitCTPDF(int iPDF, std::string file);
        void InitC2PDF(std::string file) {return;};
        void InitLHAPDFSet(std::string pdfName);
        int pdfType;
        LHAPDF::PDF* pdf;
        std::vector<LHAPDF::PDF*> pdfSet;
		LHAPDF::AlphaS_ODE as;

        double xmin, qini, qmax, nloops, nf;
};

#endif
