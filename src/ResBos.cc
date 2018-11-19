#include "ResBos/ResBos.hh"
#include "ResBos/Beam.hh"
#include "ResBos/Calculation.hh"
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
    : settings(_settings), process(_process), calc(_calc), beams(_beams) {}

ResBos::~ResBos(){
    delete settings;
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
    if(!Cuts(momenta)) return 0;
    std::vector<double> result = calc -> GetPoint(Q,y,qt);
    double MEwt = process -> ME(Point,result);

    if(WriteHists()) FillHists(momenta,MEwt*PSwt);

    return MEwt*PSwt;
}

double ResBos::GetMatrixElement(double *x) const {
    std::vector<double> result = calc -> GetPoint(x[0], x[1], x[2]);
    std::vector<double> Point = {x[0], x[1], x[2], x[3], x[4]};
    return process -> ME(Point, result);
}

bool ResBos::SetupMCFMInterface(std::string filename) {
    std::cout << "here" << std::endl;    
}

bool ResBos::Cuts(const std::vector<FourVector>& momenta) const {
    return true;
}

bool ResBos::WriteHists() const {
    return writeHists_;
}

bool ResBos::FillHists(const std::vector<FourVector>& momenta, const double& wgt) const {
    return true;
}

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

RESBOS* CreateResbos(char* fname, size_t len) {
    std::string filename(fname, 0, len);

    RESBOS* resbos = new RESBOS(); 

    // Load Settings

    // Setup beams
    
    // Setup process
    
    // Setup calculation
    
    return resbos;
}

void DeleteResbos(RESBOS* resbos) {
    delete resbos;
}

double MatrixElement(const RESBOS* resbos, double* x) {
    std::cout << "Calling matrix element" << std::endl;
    std::cout << "Q = " << x[0] << std::endl;
    std::cout << "qt = " << x[1] << std::endl;
    std::cout << "y = " << x[2] << std::endl;
    std::cout << "cost = " << x[3] << std::endl;
    std::cout << "phi = " << x[4] << std::endl;
    return 3;
    //return resbos -> GetMatrixElement(x);
}
