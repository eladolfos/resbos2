#include "ResBos/main.hh"
#include "ResBos/Random.hh"
#include "ResBos/Histogram.hh"

#ifdef DEBUG
#define LOGGING_LEVEL_1
#endif

#include "ResBos/Logger.hh"

// Main function
int main(int argc, char* argv[]) {
    // Parse the command line options
//    cxxopts::Options options("ResBos2","ResBos2: A Monte Carlo Resummation code");
//    options.add_options()
//        ("p,process","Change the input process file. Default is resbos.config",cxxopts::value<std::string>())
//        ("m,params","Change the input parameter file. Default is standard.dat",cxxopts::value<std::string>())
//        ("c,cuts","Change the input cuts file. Default is cuts.dat",cxxopts::value<std::string>());
//
//    options.parse(argc, argv);


    // Default config file to be used
    std::string processFile = "resbos.config";
    std::string modelFile = "standard.dat";
    std::string cutFile = "cuts.dat";

    // Setup the ResBos class to hold all the needed peices
    LOG("Starting ResBos");
    ResBos::ResBos *resbos = new ResBos::ResBos();

    LOG("Process File: " + processFile);
    LOG("Model File: " + modelFile);
    LOG("Cuts File: " + cutFile);

    // Load the settings files
    LOG("Loading the settings files");
    std::vector<std::string> cfgFiles = {processFile, cutFile, modelFile};
    IO::Settings settings(cfgFiles);
    resbos -> SetSettings(&settings);

    // PDF Initialization
    LOG("Initializing PDF");
    Utility::PDF* pdf = new Utility::PDF(&settings);
    std::map<std::thread::id,Utility::PDF*> pdfs;
    int nThreads = 4;
    pool = new ThreadPool(nThreads);
    pool -> GetIDs();
    std::vector<std::thread::id> ids(nThreads);
    for(int i = 0; i < nThreads; i++) {
        pdfs[pool->GetID(i)] = new Utility::PDF(&settings);
    }
    pdfs[std::this_thread::get_id()] = pdf;
    Utility::Hoppet* hoppet = new Utility::Hoppet(pdf -> GetPDF(), settings.GetSetting<double>("mc"),
            settings.GetSetting<double>("mb"), settings.GetSetting<double>("mt"));

    // Setup the beams
    LOG("Setting up the Beams");
    std::pair<Beam::Beam*,Beam::Beam*> beams = Beam::Beam::MakeBeams(settings.GetSetting<std::string>("beam"),settings.GetSetting<double>("ecm"));
    beams.first -> SetPDF(pdf);
    beams.second -> SetPDF(pdf);
    beams.first -> SetHoppet(hoppet);
    beams.second -> SetHoppet(hoppet);
    resbos -> SetBeams(beams);

    // Setup the process class
    LOG("Setting up the Process");
    std::shared_ptr<ResBos::Process> process = ResBos::ProcessFactory::Instance().Create(
            settings.GetSetting<std::string>("Process"),resbos,settings);
    if(process == nullptr) throw std::runtime_error("ResBos: Invalid Process type");
    process -> Initialize(settings);
    resbos -> SetProcess(process);

    // Setup the calculation class
    LOG("Setting up the Calculation"); 
    std::shared_ptr<ResBos::Calculation> calc = ResBos::CalculationFactory::Instance().Create(
            settings.GetSetting<std::string>("XSec"));
    if(calc == nullptr) throw std::runtime_error("ResBos: Invalid calculation mode");
    resbos -> SetCalculation(calc);
    calc -> Initialize(&settings,resbos);
    calc -> GridSetup(settings);

    // Check if calculation grid exists already and not in fitting mode
    if(!calc -> LoadGrid() && settings.GetSetting<std::string>("Mode") != "Fit") { 

        // Setup the convolutions
        LOG("Setting up the Convolutions");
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
        LOG("Setting up the Calculation grid");
        calc -> GridGen();
        calc -> SaveGrid();

    }

    delete pool;

    LOG("Beginning VEGAS integration");
    Vegas v2(5, settings.GetSetting<int>("iseed"), settings.GetSetting<int>("itmax1"), settings.GetSetting<int>("ncall1"),settings.GetSetting<int>("nThreads"));
    std::vector<double> low2 = {0,0,0,0,0}, high2 = {1,1,1,1,1};
    v2.SetRange(low2,high2);
    v2.VEGAS(resbos->GetXSect());
    v2.init = 1;
//    process -> ToggleWrite();
    v2.itmx = settings.GetSetting<int>("itmax2");
    v2.SetNCalls(settings.GetSetting<int>("ncall2"));
    v2.VEGAS(resbos->GetXSect());

//    process -> FinalizeHist(settings -> GetSetting<int>("itmax2"));

    // Clean-up
    LOG("Cleaning up");
    delete resbos;

    LOG("ResBos finished successfully");
    return 0;
}

// Function to generate the grids. Currently, only ouputs to file. Probably should write a class for this.
//std::map<std::string,Utility::Grid3D*> GridGen(Process::Process* p, const IO::Settings &s, Grids g) {
//    // Names of files for the binning of the grid
//    std::string qGridFile = s.GetSetting<std::string>("QGrid");
//    std::string qtGridFile = s.GetSetting<std::string>("QtGrid");
//    std::string yGridFile = s.GetSetting<std::string>("YGrid");
//
//    // Vectors for the grids being used
//    std::vector<double> qGrid  = GetVect(qGridFile),
//                        qtGrid = GetVect(qtGridFile),
//                        yGrid  = GetVect(yGridFile);
//
//    // Initialize the possibly needed classes 
//    // (May put into main class and use polymorphism to reduce code size here.)
//    ResBos::Resummation resum(s,p);
//    ResBos::Asymptotic asym(s,p);
//    ResBos::DeltaSigma delSig(s,p); 
//
//    // Move to save area
//    //// Create output file name, write header, and setup how the results should be printed
//    //std::ofstream output("Grids/"+s -> GetSetting<std::string>("GridName"));
//    //WriteHeader(s,output, g);
//    //output << std::scientific << std::setprecision(5);
//
//    // Vector to store the results of the calculations at each phase space point
//    std::vector<double> resumResult, asymResult, delSigResult;
//
//    // Set up the 3D grids to store all the information in
//    std::map<std::string,Utility::Grid3D*> grid;
//    Utility::Grid3D *gridResumSym = new Utility::Grid3D(qGrid,yGrid,qtGrid);
//    Utility::Grid3D *gridResumAsym = new Utility::Grid3D(qGrid,yGrid,qtGrid);
//    Utility::Grid3D *gridAsymSym = new Utility::Grid3D(qGrid,yGrid,qtGrid);
//    Utility::Grid3D *gridAsymAsym = new Utility::Grid3D(qGrid,yGrid,qtGrid);
//    Utility::Grid3D *gridDelSigSym = new Utility::Grid3D(qGrid,yGrid,qtGrid);
//    Utility::Grid3D *gridDelSigAsym = new Utility::Grid3D(qGrid,yGrid,qtGrid);
//    grid["resumSym"]=gridResumSym;
//    grid["resumAsym"]=gridResumAsym;
//    grid["AsymSym"]=gridAsymSym;
//    grid["AsymAsym"]=gridAsymAsym;
//    grid["DelSigSym"]=gridDelSigSym;
//    grid["DelSigAsym"]=gridDelSigAsym;
//
//    // Loop over all the points for the grids. Should be parallelized to improve speed!!
//    for(auto q : qGrid) {
//        for(auto y : yGrid) {
//            for(auto qt : qtGrid) {
//                switch(g) {
//                    case Grids::Tot:
//                        resumResult = resum.GetCalc(q,qt,y);
//                        asymResult = asym.GetCalc(q,qt,y);
//                        grid["resumSym"] -> AddPoint(q,y,qt,resumResult[0]);
//                        grid["resumAsym"] -> AddPoint(q,y,qt,resumResult[1]);
//                        grid["AsymSym"] -> AddPoint(q,y,qt,asymResult[0]);
//                        grid["AsymAsym"] -> AddPoint(q,y,qt,asymResult[1]);
//                        break;
//                    case Grids::Resum:
//                        resumResult = resum.GetCalc(q,qt,y);
//                        grid["resumSym"] -> AddPoint(q,y,qt,resumResult[0]);
//                        grid["resumAsym"] -> AddPoint(q,y,qt,resumResult[1]);
//                        break;
//                    case Grids::Asym:
//                        asymResult = asym.GetCalc(q,qt,y);
//                        grid["AsymSym"] -> AddPoint(q,y,qt,asymResult[0]);
//                        grid["AsymAsym"] -> AddPoint(q,y,qt,asymResult[1]);
//                        break;
//                    case Grids::DelSig:
//                        delSigResult = delSig.GetCalc(q,qt,y);
//                        grid["DelSigSym"] -> AddPoint(q,y,qt,delSigResult[0]);
//                        grid["DelSigAsym"] -> AddPoint(q,y,qt,delSigResult[1]);
//                        break;
//                }
//            }
//        }
//    }
//
//    return grid;
//}
//
//// Read in the grid points to generate the grid at
//std::vector<double> GetVect(std::string filename) {
//    std::ifstream input(filename);
//
//    std::vector<double> x_;
//    std::string dummy;
//
//    while(std::getline(input,dummy)) {
//        x_.push_back(atof(dummy.c_str()));
//    }
//
//    input.close();
//
//    return x_;
//}
//
//// Write the header in the old resbos format, should update at the end
//void WriteHeader(IO::Settings *s, std::ofstream &output, Grids g) {
//    int mode;
//    switch(g) {
//        case Grids::Tot:
//            mode = 0;
//            break;
//        case Grids::Resum:
//            mode = 0;
//            break;
//        case Grids::Asym:
//            mode = 2;
//            break;
//        case Grids::DelSig:
//            mode = 1;
//            break;
//    }
//
//    output << " ecm, ibeam, lto, iproc, iResScheme, fract_n, fCxFCxF, fCxF, fSud, i_pma" << std::endl;
//    output << s->GetSetting<double>("ecm") << " 1 " << mode << " 0  0  0  0  0  0" << std::endl;
//    output << "ISET, INONPERT, IFLAG_C3, C1, C2, C3, C4, KinCorr" << std::endl;
//    output << "11900     4   1      1.12292  1\n 1.12292 1 0" << std::endl;
//    output << "MT, MW, MZ, MH, MA" << std::endl;
//    output << s->GetSetting<double>("mt") << "  " << s->GetSetting<double>("mw") << "  " << s->GetSetting<double>("mz") << std::endl;
//    output << s->GetSetting<double>("mh") << "  0" << std::endl;
//    output << "  TYPE_V:   " << s->GetSetting<std::string>("Process") << std::endl;
//    output << "bmax,g1,g2,g3,Q0in: " << s->GetSetting<std::string>("bmax") << "  0.181  0.167  0.003  1.55" << std::endl;
//    output << " Mass of V,h1,A1,A2,A3,B1,B2,Nf,norder,n_sud_a,n_sud_b,n_wil_c,i_fsr,R" << std::endl;
//    output << s->GetSetting<double>("mz") << "  1.12292 1.333333\n 2.30272 -2 1.90086" << std::endl;
//    output << "5 " << s->GetSetting<int>("AOrder") << "  " << s->GetSetting<int>("BOrder") << "  " << s->GetSetting<int>("COrder") << " 0  0" << std::endl;
//    output << "  Q,qT,y, CSS LO, CSS A3, ASY LO, ASY A3" << std::endl;
//}

//std::vector<Calc::Variation*> GetVariations(IO::Settings *s, Process::Process *p, Utility::Hoppet *hoppet, Calc::Convolution *conv) {
//    std::vector<Calc::Variation*> vars;
//    std::vector<Conv> convs = {Conv::C1,Conv::C1P1,Conv::C1P1P1,Conv::C1P2,Conv::C2,Conv::C2P1};
//    if(s -> KeyExisits("ScaleVar")) {
//        if(!s -> GetSetting<std::string>("ScaleVar").empty()) {
//            std::string tmp = s -> GetSetting<std::string>("ScaleVar");
//            size_t pos = 0;
//            std::vector<std::string> tokens;
//            while( (pos = tmp.find(" ")) != std::string::npos) {
//                tokens.push_back(tmp.substr(0,pos));
//                tmp.erase(0, pos+1);
//            }
//            tokens.push_back(tmp);
//            for(auto token : tokens) {
//                if(std::count(token.begin(), token.end(), ',') == 1) {
//                    double muF = std::stod(token.substr(0,token.find(",")));
//                    double muR = std::stod(token.substr(token.find(",")+1,token.length()));
//                    Calc::Convolution *convolution = new Calc::Convolution(*conv);
//                    std::string name = "Scale_muF_"+std::to_string(muF)+"_muR_"+std::to_string(muR);
//                    convolution->GenerateGrid(Conv::C);
//                    Calc::Variation *var = new Calc::Variation(name,convolution);
//                    var -> SetScales(muF,muR);
//                    vars.push_back(var);
//                } else if(std::count(token.begin(), token.end(), ',') == 2) {
//                    double C1 = std::stod(token.substr(0,token.find(",")));
//                    std::string tmp = token.substr(token.find(",")+1,token.length());
//                    double C2 = std::stod(tmp.substr(0,tmp.find(",")));
//                    double C3 = std::stod(tmp.substr(tmp.find(",")+1,tmp.length()));
//                    Calc::Convolution *convolution = new Calc::Convolution(*conv);
//                    convolution -> SetC1C2C3(C1,C2,C3);
//                    convolution -> GenerateGrid(Conv::C);
//                    std::string name = "Scale_C1_"+std::to_string(C1).substr(0,3)+"_C2_"+std::to_string(C2).substr(0,3)+"_C3_"+std::to_string(C3).substr(0,3);
//                    Calc::Variation *var = new Calc::Variation(name,convolution);
//                    var -> SetScales(C1,C2,C3);
//                    var -> SetPostfix();
//                    vars.push_back(var);
//                } else throw std::runtime_error("ScaleVar: Invalid form. For asymptotic piece it should be muF, muR. For resummed piece it should be C1,C2,C3.");
//            }
//        }
//    }
//    if(s -> KeyExisits("PDFVar")) {
//        if(s -> GetSetting<bool>("PDFVar")) {
//            for(int i = 1; i < p -> pdf -> nPDFs(); i++) {
//                // PDF Initialization
//                Utility::PDF* pdf = new Utility::PDF(s->GetSetting<std::string>("PDF"),i,s);
//                std::map<std::thread::id,Utility::PDF*> pdfs;
//                pool -> GetIDs();
//                int nThreads = 4;
//                for(int j = 0; j < nThreads; j++) {
//                    pdfs[pool->GetID(j)] = new Utility::PDF(s->GetSetting<std::string>("PDF"),i,s);
//                }
//                pdfs[std::this_thread::get_id()] = pdf;
//                // Calculate the needed convolution grids if needed
//                Calc::Convolution *convolution = new Calc::Convolution(s->GetSetting<int>("COrder"),p->GetScheme(),p, s);
//                std::vector<Conv> convs = {Conv::C1,Conv::C1P1,Conv::C1P1P1,Conv::C1P2,Conv::C2,Conv::C2P1};
//
//                //Check for each grid before generating it. If it exists load it instead
//                hoppet -> SwitchSet(pdf -> GetPDF());
//                for(auto conv : convs) {
//                    if(Calc::CheckGrid(s,conv)) {
//                        convolution->SetHoppet(hoppet);
//                        convolution->LoadGrid(s,conv);
//                    } else {
//                        convolution->GenerateGrid(pdfs,hoppet,conv);
//                        convolution->SaveGrid(s,conv);
//                    }
//                }
//                convolution->GenerateGrid(pdfs,hoppet,Conv::C);
//                std::string name = "PDF_" + std::to_string(i);
//                Calc::Variation *var = new Calc::Variation(name,convolution);
//                var -> SetScales(QCD::B0,1,QCD::B0);
//                var -> SetPDF(i);
//                var -> SetPostfix();
//                vars.push_back(var);
//            }
//        }
//    }
//    hoppet -> SwitchSet(p -> pdf -> GetPDF());
//    return vars;
//}
