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
    std::string filename(fname, 0, len+1);

    RESBOS* resbos = new RESBOS(); 

    // Load Settings
    std::vector<std::string> cfgFiles = {fname, "standard.dat", "cuts.dat"}; 
    IO::Settings settings(cfgFiles);
    resbos -> SetSettings(&settings);

    // Setup beams
    Utility::PDF* pdf = new Utility::PDF(&settings);
    std::map<std::thread::id, Utility::PDF*> pdfs;
    pdfs[std::this_thread::get_id()] = pdf;
    Utility::Hoppet *hoppet = new Utility::Hoppet(pdf -> GetPDF(), 
            settings.GetSetting<double>("mc"), settings.GetSetting<double>("mb"),
            settings.GetSetting<double>("mt"));

    std::pair<Beam::Beam*, Beam::Beam*> beams = Beam::Beam::MakeBeams(
            settings.GetSetting<std::string>("beam"), settings.GetSetting<double>("ecm"));
    beams.first -> SetPDF(pdf);
    beams.second -> SetPDF(pdf);
    beams.first -> SetHoppet(hoppet);
    beams.second -> SetHoppet(hoppet);
    resbos -> SetBeams(beams);
    
    // Setup process
    std::shared_ptr<ResBos::Process> process = ResBos::ProcessFactory::Instance().Create(
            settings.GetSetting<std::string>("Process"),resbos,settings);
    if(process == nullptr) throw std::runtime_error("ResBos: Invalid Process type");
    process -> Initialize(settings);
    resbos -> SetProcess(process);
    
    // Setup calculation
    std::shared_ptr<ResBos::Calculation> calc = ResBos::CalculationFactory::Instance().Create(
            settings.GetSetting<std::string>("XSec"));
    if(calc == nullptr) throw std::runtime_error("ResBos: Invalid calculation mode");
    resbos -> SetCalculation(calc);
    calc -> Initialize(&settings,resbos);
    calc -> GridSetup(settings);
    
    // Check if calculation grid exists already and not in fitting mode
    if(!calc -> LoadGrid() && settings.GetSetting<std::string>("Mode") != "Fit") { 

        // Setup the convolutions
        bool gridGen;
        if(settings.GetSetting<std::string>("GridGen") == "true") gridGen = true;
        else gridGen = false;
        Beam::Convolution *conv = new Beam::Convolution(resbos, pdf, hoppet, gridGen,
                calc -> GetCOrder(), calc -> GetScheme(), calc -> GetC1(),
                calc -> GetC2(), calc -> GetC3());
        conv -> SetPDFs(pdfs);
        std::vector<Conv> convEnums = {
            Conv::C1, Conv::C1P1, Conv::C1P1P1, Conv::C1P2, Conv::C2, Conv::C2P1
        };
        
        // If using Convolution interpolation grids, then try to load.
        // If it fails to load, it means it doesn't exist and needs to be generated
        // After generating, save the grid so it can be loaded next time
        if(gridGen) {
            for(auto convEnum : convEnums) {
                if(!conv -> LoadGrid(convEnum)) {
                    conv -> GenerateGrid(convEnum);
                    conv -> SaveGrid(convEnum);
                }
            }
        }

        if(settings.GetSetting<std::string>("XSec") == "Resummation") conv -> GenerateGrid(Conv::C);

        beams.first -> SetConvolution(conv);
        beams.second -> SetConvolution(conv);

        // Setup the calculation grid
        calc -> GridGen();
        calc -> SaveGrid();

    }
    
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
