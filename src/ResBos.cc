#include "ResBos/ResBos.hh"
#include "ResBos/Beam.hh"
#include "ResBos/Calculation.hh"
#include "ResBos/Cuts.hh"
#include "ResBos/Electroweak.hh"
#include "ResBos/Histogram.hh"
#include "ResBos/Pdf.hh"
#include "ResBos/Process.hh"
#include "ResBos/Settings.hh"

namespace ResBos {

ResBos::ResBos() {
    settings = nullptr;
    process = nullptr;
    calc = nullptr;
}

ResBos::ResBos(IO::Settings* _settings, Process* _process, Calculation* _calc,
       std::pair<Beam::Beam*,Beam::Beam*> _beams) 
    : settings(_settings), process(_process), calc(_calc), beams(_beams) {
        cuts = std::unique_ptr<Cuts>(new Cuts(settings));
        hists = std::unique_ptr<HistogramCollection>(new HistogramCollection(settings));
    }

ResBos::~ResBos(){}

void ResBos::SetSettings(IO::Settings *s) {
    settings = s;
    cuts = std::unique_ptr<Cuts>(new Cuts(settings));
    hists = std::unique_ptr<HistogramCollection>(new HistogramCollection(settings));
}

std::function<double(double*, double)> ResBos::GetXSect() const {
    auto func = [this](double *x, double wgt) {return XSect(x,wgt);};
    return func;
}

double ResBos::XSect(double *x, double wgt) const {
    std::vector<double> Point(process -> GetNDim());
    std::vector<FourVector> momenta;
    double PSwt = process -> GetPhaseSpacePoint(x,Point,momenta);
    double Q = Point[0], qt = Point[1], y = Point[2];
    if(PSwt == 0) return 0;
    if(!cuts->MakeCuts(process->PIDs(),momenta)) return 0;
    std::vector<double> result = calc -> GetPoint(Q,qt,y);
    double MEwt = process -> ME(Point,result);

    if(WriteHists()) {
        double histwgt = wgt*MEwt*PSwt/settings->GetSettingInt("itmax2");    
        hists->FillHists(process->PIDs(),momenta,histwgt);
    }

    return MEwt*PSwt;
}

double ResBos::GetMatrixElement(double *x) const {
    std::vector<double> Point = {x[0], x[1], x[2], x[3], 0};
    double Q = Point[0], qt = Point[1], y = Point[2];
    std::vector<double> result = calc -> GetPoint(Q,qt,y);
    return process -> ME(Point, result);
}

bool ResBos::SetupMCFMInterface(std::string filename) {
    std::cout << "here" << std::endl;    
}

void ResBos::InitElectroweak(double mZ, double mW, double GF) {
    GetProcess() -> GetEW() -> MCFMInit(mZ, mW, GF); 
    GetProcess() -> InitializeMCFM();
}

bool ResBos::WriteHists() const {
    return writeHists_;
}

bool ResBos::FinalizeHist() {
    return hists -> Finalize();   
}

bool ResBos::SaveHists() const {
    return hists -> SaveHists();
}

//bool ResBos::FillHists(const std::vector<FourVector>& momenta, const double& wgt) const {
//    return true;
//}

double ResBos::H(const int& order, const double& Q) const {
    double value = 0;
    switch(order) {
        case 2:
            value += process -> H2(Q);
            value *= GetAlpi(Q);
        case 1:
            value += process -> H1();
            value *= GetAlpi(Q);
        case 0:
            return value + 1;
    }
}

double ResBos::GetECM() const { 
    if(beams.first -> Energy() != beams.second -> Energy()) 
        throw std::runtime_error("Beam: Beams have different center of mass energies. Check input file.");

    return 2*beams.first -> Energy();
}

double ResBos::GetAlpi(double Q) const {
    return beams.first -> GetPDF() -> Alpi(Q);
}

int ResBos::GetNF(const double& Q) const {
    return beams.first -> GetPDF() -> NF(Q);
}

std::string ResBos::GetPDFName() const {
    return beams.first -> GetPDF() -> GetName();
}

int ResBos::GetISet() const {
    return beams.first -> GetPDF() -> GetISet();
}

}
