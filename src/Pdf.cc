#include "Error.hh"
#include "Pdf.hh"
#include "Settings.hh"

PDF::PDF(Settings *s) {
	std::cout << s -> GetPDF() << std::endl;
	InitPDF(s);
}

PDF::PDF(std::string pdfName) {
    InitLHAPDF(pdfName);
}

void PDF::InitLHAPDF(std::string pdfName) {
    LHAPDF::PDFSet PDF(pdfName);
    pdf = PDF.mkPDF(0);
    pdfType = 1;
	// Set up alphas ode based on PDF to get number of active flavors
	as.setOrderQCD(4);
	as.setMZ(91.18);//s->GetMZ());
	as.setAlphaSMZ(Alphas(91.18));//s->GetMZ()));
	as.setQuarkMass(1, 0);//s -> GetM(1));
	as.setQuarkMass(2, 0);//s -> GetM(2));
	as.setQuarkMass(3, 0);//s -> GetM(3));
	as.setQuarkMass(4, 1.3);//s -> GetM(4));
	as.setQuarkMass(5, 4.1);//s -> GetM(5));
	as.setQuarkMass(6, 172);//s -> GetMT());
}

void PDF::InitPDF(Settings *s) {
    if(s -> GetPDFName() == "LHAPDF" ) {
        InitLHAPDF(s->GetPDF());
        pdfType = 1;
    } else if(s -> GetPDF() > 13000 && s -> GetPDF() < 14000) {
        std::cout << " iFast = 2 must be used with 13000<iPDF<14000" << std::endl;
        std::cout << " Using CxfCxf grids for calculations" << std::endl;
        s -> SetFast(2);
        InitC2PDF(s -> GetPDFName());
        pdfType = 2;
    } else {
        InitCTPDF(s->GetPDF(), s->GetPDFName());
        pdfType = 0;
    }

	// Set up alphas ode based on PDF to get number of active flavors
	as.setOrderQCD(4);
	as.setMZ(91.18);//s->GetMZ());
	as.setAlphaSMZ(Alphas(91.18));//s->GetMZ()));
	as.setQuarkMass(1, 0);//s -> GetM(1));
	as.setQuarkMass(2, 0);//s -> GetM(2));
	as.setQuarkMass(3, 0);//s -> GetM(3));
	as.setQuarkMass(4, 1.3);//s -> GetM(4));
	as.setQuarkMass(5, 4.1);//s -> GetM(5));
	as.setQuarkMass(6, 172);//s -> GetMT());
}

void PDF::InitLHAPDF(int iPDF) {
    #if LHAPDF_MAJOR_VERSION == 6
        pdf = LHAPDF::mkPDF(iPDF);
    #else
        int set = iPDF/1000;
        set *= 1000;
        int member = iPDF-set;
        LHAPDF::initPDF(iPDF,member);
    #endif
}

void PDF::InitCTPDF(int i, std::string file){
    setct14_(file.c_str()); 
    ct14getpars_(xmin, qini, qmax, nloops, nf);
}

double PDF::Alphas(double Q){
    if(pdfType == 0) return ct14alphas_(Q);
    else if(pdfType == 1) return pdf -> alphasQ(Q);
    else error(" Grid already contains alphas and should not be called", alphasError);
}

double PDF::Apdf(int pid, double x, double Q) {
    if(pdfType == 0) {
        if(pid == 1) pid = 2;
        else if(pid == 2) pid = 1;
        else if(pid == -1) pid = -2;
        else if(pid == -2) pid = -1;
        return partonx12_(pid, x, Q);
    } else if(pdfType == 1) return pdf->xfxQ(pid,x,Q)/x;
    else if(pdfType == 2) error(" Grid already has preformed the pdf convolutions, and should not be called", fxError);
}

int PDF::NFL(double Q) {
	return as.numFlavorsQ(Q);
}
