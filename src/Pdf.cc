#include "Error.hh"
#include "Pdf.hh"
#include "Settings.hh"

#include <mutex>
#include <thread>

PDF::PDF(Settings *s) {
	InitPDF(s);
}

void PDF::InitLHAPDF(std::string pdfName, int Set) {
	LHAPDF::PDFSet PDF(pdfName);
	pdf = PDF.mkPDF(Set);
}

void PDF::InitLHAPDFSet(std::string pdfName) {
	LHAPDF::PDFSet PDF(pdfName);
	pdfSet = PDF.mkPDFs();
}

void PDF::InitPDF(Settings *s) {
	std::string pdfName = s -> GetSetting<std::string>("PDF");
	if(pdfName.find("pds") == pdfName.npos ) {
		if(s -> GetSetting<int>("iSet") >= 0) { 
			InitLHAPDF(pdfName, s->GetSetting<int>("iSet"));
			pdfType = 1;
		} else {
			InitLHAPDFSet(pdfName);
			pdfType = 3;
		}
	} else {
		InitCTPDF(s->GetSetting<int>("iSet"),pdfName);
		pdfType = 0;
	}

	// Set up alphas ode based on PDF to get number of active flavors
	as.setOrderQCD(4);
	as.setMZ(s->GetSetting<double>("mz"));
	as.setAlphaSMZ(Alphas(s->GetSetting<double>("mz")));
	as.setQuarkMass(1, s -> GetSetting<double>("md"));
	as.setQuarkMass(2, s -> GetSetting<double>("mu"));
	as.setQuarkMass(3, s -> GetSetting<double>("ms"));
	as.setQuarkMass(4, s -> GetSetting<double>("mc"));
	as.setQuarkMass(5, s -> GetSetting<double>("mb"));
	as.setQuarkMass(6, s -> GetSetting<double>("mt"));
}

void PDF::InitCTPDF(int i, std::string file){
	setct14_(file.c_str()); 
	ct14getpars_(xmin, qini, qmax, nloops, nf);
}

double PDF::Alphas(double Q){
    std::lock_guard<std::mutex> lock(alphasLock);
	if(pdfType == 0) return ct14alphas_(Q);
	else if(pdfType == 1) return pdf -> alphasQ(Q);
	else if(pdfType == 3) return pdfSet[0] -> alphasQ(Q);
	else throw std::runtime_error("PDF: Grid already contains alphas and should not be called");
}

double PDF::Alphas(double Q, int Set){
	return pdfSet[Set] -> alphasQ(Q);
}

std::vector<double> PDF::ApdfSet(int pid, double x, double Q) {
	std::vector<double> result;
	for(int i = 0; i < pdfSet.size(); i++) {
		result.push_back(pdfSet[i] -> xfxQ(pid, x, Q)/x);
	}

	return result;
}

double PDF::Apdf(int pid, double x, double Q) {
    if(x > 1) return 0;
//  std::lock_guard<std::mutex> lock(pdfMutex);
	if(pdfType == 0) {
		if(pid == 1) pid = 2;
		else if(pid == 2) pid = 1;
		else if(pid == -1) pid = -2;
		else if(pid == -2) pid = -1;
		return partonx12_(pid, x, Q);
	} else if(pdfType == 1) {
        if(!pdf->inRangeQ2(Q*Q)) return 0;
        return pdf->xfxQ2(pid,x,Q*Q)/x;
    }
	else if(pdfType == 2) throw std::runtime_error("Grid already has preformed the pdf convolutions, and should not be called");
}

double PDF::Apdf(int pid, double x, double Q, int set) {
    if(x > 1) return 0;
//  std::lock_guard<std::mutex> lock(pdfMutex);
	if(pdfType == 0) {
		if(pid == 1) pid = 2;
		else if(pid == 2) pid = 1;
		else if(pid == -1) pid = -2;
		else if(pid == -2) pid = -1;
		return partonx12_(pid, x, Q);
	} else if(pdfType == 1) {
        if(!pdf->inRangeQ2(Q*Q)) return 0;
        return pdf->xfxQ2(pid,x,Q*Q)/x;
	} else if(pdfType == 3) {
        if(!pdfSet[set]->inRangeQ2(Q*Q)) return 0;
        return pdfSet[set]->xfxQ2(pid,x,Q*Q)/x;
    } else if(pdfType == 2) throw std::runtime_error("Grid already has preformed the pdf convolutions, and should not be called");
}

void PDF::AXpdfVec(const double &x, const double &Q, double *res) {
	if(pdfType == 0) {
		for(int pid = -6; pid <= 6; pid++) {
			if(pid == 1) pid = 2;
			else if(pid == 2) pid = 1;
			else if(pid == -1) pid = -2;
			else if(pid == -2) pid = -1;
			double xCT = x, QCT = Q;
			res[pid+6] = partonx12_(pid,xCT,QCT)*x;
		}
	} else if(pdfType == 1) {
		std::vector<double> resVec;
		pdf->xfxQ2(x,Q*Q,resVec);
		for(int i = 0; i < resVec.size(); i++) {
			res[i] = resVec[i];
		}
	}
}

void PDF::AXpdfVec(const double &x, const double &Q, double *res, int set) {
	if(pdfType == 0) {
		for(int pid = -6; pid <= 6; pid++) {
			if(pid == 1) pid = 2;
			else if(pid == 2) pid = 1;
			else if(pid == -1) pid = -2;
			else if(pid == -2) pid = -1;
			double xCT = x, QCT = Q;
			res[pid+6] = partonx12_(pid,xCT,QCT)*x;
		}
	} else if(pdfType == 1) {
		std::vector<double> resVec;
		pdf->xfxQ2(x,Q*Q,resVec);
		for(int i = 0; i < resVec.size(); i++) {
			res[i] = resVec[i];
		}
	} else if(pdfType == 3) {
		std::vector<double> resVec;
		pdfSet[set]->xfxQ2(x,Q*Q,resVec);
		for(int i = 0; i < resVec.size(); i++) {
			res[i] = resVec[i];
		}
	}
}

int PDF::NFL(double Q) {
//  std::lock_guard<std::mutex> lock(nfMutex);
	int nf = as.numFlavorsQ(Q);
	if(nf > 5) nf = 5;
	return nf;
}
