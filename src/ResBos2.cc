#include "ResBos2.hh"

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

    // Load the settings files
    std::vector<std::string> cfgFiles = {processFile, cutFile, modelFile};
    IO::Settings *settings = new IO::Settings(cfgFiles);

    // PDF Initialization
    Utility::PDF* pdf = new Utility::PDF(settings);
    std::map<std::thread::id,Utility::PDF*> pdfs;
    int nThreads = 4;
    pool = new ThreadPool(nThreads);
    pool -> GetIDs();
    std::vector<std::thread::id> ids(nThreads);
    for(int i = 0; i < nThreads; i++) {
        pdfs[pool->GetID(i)] = new Utility::PDF(settings);
    }
    pdfs[std::this_thread::get_id()] = pdf;
    mainThread = std::this_thread::get_id();
    Utility::Hoppet* hoppet = new Utility::Hoppet(pdf -> GetPDF(), settings -> GetSetting<double>("mc"), settings -> GetSetting<double>("mb"), settings -> GetSetting<double>("mt"), 36);

    // Setup the process class
    Process::Process *process = Process::ProcessFactory::Get() -> CreateProcess(settings -> GetSetting<std::string>("Process"));
    if(process == NULL) throw std::runtime_error("Process: Invalid Process type");
    process -> pdf = pdf;
    process -> Initialize(settings);

    //Check if the resummation grid has already been generated to save computation time
    std::map<std::string,Utility::Grid3D> grids;
    if(process->FindGrids(settings)) {
        grids = process->LoadGrids(settings);
    } else {
        // Calculate the needed convolution grids if needed
        Calc::Convolution *convolution = new Calc::Convolution(settings->GetSetting<int>("COrder"),process->GetScheme(),process, settings);
        std::vector<Conv> convs = {Conv::C1,Conv::C1P1,Conv::C1P1P1,Conv::C1P2,Conv::C2,Conv::C2P1};

        //Check for each grid before generating it. If it exists load it instead
        for(auto conv : convs) {
            if(Calc::CheckGrid(settings,conv)) {
                convolution->SetHoppet(hoppet);
                convolution->LoadGrid(settings,conv);
            } else {
                convolution->GenerateGrid(pdfs,hoppet,conv);
                convolution->SaveGrid(settings,conv);
            }
        }
        convolution->GenerateGrid(pdfs,hoppet,Conv::C);
        if(settings -> KeyExisits("ScaleVar") || settings -> KeyExisits("PDFVar")) process -> SetVariations(GetVariations(settings,process,hoppet,convolution));
        process -> InitHist();
        delete pool;

        // Store the grids into the process class for later use
        process ->  SetConvolutions(convolution);

        // Setup asymptotic class and test it
        Calc::Asymptotic asym(process,settings);
        asym.Test();
        std::vector<double> resultAsym = asym.GetAsymptotic(60.0,1.004,-2.8);
        std::cout << resultAsym[0] << "  " << resultAsym[2] << std::endl;

        // Setup DeltaSigma class and test it
        Calc::DeltaSigma delSig(process,settings);
        delSig.Test();
        std::vector<double> resultDelSig = delSig.GetDeltaSigma(91.18,3,0);
        std::cout << resultDelSig[0] << std::endl;

        // Setup resummation class and test it
        Calc::Resummation resum(process,settings);
        resum.TestBSpace();
        std::vector<double> result = resum.GetResummation(60.0,1.004,-2.8);
        //using namespace std::placeholders;
        //auto FTransformFunc = std::function<double(double)>(std::bind(&Calc::Resummation::GetResummationVegasTest,resum,60.0,1.004,-2.8,_1));
        //Utility::Integrate FTransformInt(FTransformFunc);
        //double res = FTransformInt.Adzint(0,2,1E-16,1E-8,2,2);
  
        //std::cout << result[0] << "  " << res << std::endl;
   
        // Generate the grid based off of the input
        Grids g;
        std::string gridType = settings -> GetSetting<std::string>("XSec");
        std::transform(gridType.begin(),gridType.end(),gridType.begin(),(int(*)(int))std::tolower);
        if(gridType.compare("resum") == 0) g = Grids::Resum;
        else if(gridType.compare("tot") == 0) g = Grids::Tot;
        else if(gridType.compare("asym") == 0) g = Grids::Asym;
        else if(gridType.compare("delsig") == 0) g = Grids::DelSig;
        else throw std::runtime_error("Grid: Invalid choice of grid. Valid choices are resum, tot, asym, delsig");
        grids = GridGen(process, settings, g);

        // Setup crossing finding and test it 
        Brent b(asym, resum, 91.18,0,1E-3);
        double qtCross = b.CalcRoot(10,500);
        std::cout << qtCross << std::endl;
        std::vector<double> resumCross = resum.GetResummation(91.18,qtCross,0);
        std::vector<double> asymCross = asym.GetAsymptotic(91.18,qtCross,0);
        std::cout << resumCross[0] << "  " << asymCross[0] << std::endl;
    }
    
//    Vegas v(6, settings -> GetSetting<int>("iseed"), settings -> GetSetting<int>("itmax1"), settings -> GetSetting<int>("ncall1"));
//    std::vector<double> low = {0,0,0,0,0,0}, high = {1,1,1,1,1,1};
//    v.SetRange(low,high);
//    v.VEGAS(resum.GetXSect());
//    v.init = 1;
//    process -> ToggleWrite();
//    v.itmx = settings -> GetSetting<int>("itmax2");
//    v.SetNCalls(settings -> GetSetting<int>("ncall2"));
//    v.VEGAS(resum.GetXSect());

    //Vegas v2(5, settings -> GetSetting<int>("iseed"), settings -> GetSetting<int>("itmax1"), settings -> GetSetting<int>("ncall1"));
    //std::vector<double> low2 = {0,0,0,0,0}, high2 = {1,1,1,1,1};
    //v2.SetRange(low2,high2);
    //v2.VEGAS(asym.GetXSect());
    //v2.init = 1;
    //process -> ToggleWrite();
    //v2.itmx = settings -> GetSetting<int>("itmax2");
    //v2.SetNCalls(settings -> GetSetting<int>("ncall2"));
    //v2.VEGAS(asym.GetXSect());

    process -> FinalizeHist(settings -> GetSetting<int>("itmax2"));

    return 0;
}

// Function to generate the grids. Currently, only ouputs to file. Probably should write a class for this.
std::map<std::string,Utility::Grid3D> GridGen(Process::Process* p, IO::Settings* s, Grids g) {
    // Names of files for the binning of the grid
    std::string qGridFile = s -> GetSetting<std::string>("QGrid");
    std::string qtGridFile = s -> GetSetting<std::string>("QtGrid");
    std::string yGridFile = s -> GetSetting<std::string>("YGrid");

    // Vectors for the grids being used
    std::vector<double> qGrid  = GetVect(qGridFile),
                        qtGrid = GetVect(qtGridFile),
                        yGrid  = GetVect(yGridFile);

    // Initialize the possibly needed classes 
    // (May put into main class and use polymorphism to reduce code size here.)
    Calc::Resummation resum(p,s);
    Calc::Asymptotic asym(p,s);
    Calc::DeltaSigma delSig(p,s); 

    // Create output file name, write header, and setup how the results should be printed
    std::ofstream output(s -> GetSetting<std::string>("GridName"));
    WriteHeader(s,output, g);
    output << std::scientific << std::setprecision(5);

    // Vector to store the results of the calculations at each phase space point
    std::vector<double> resumResult, asymResult, delSigResult;

    // Set up the 3D grids to store all the information in
    std::vector<Utility::Grid3D*> grid;
    Utility::Grid3D *gridSym = new Utility::Grid3D(qGrid,yGrid,qtGrid);
    Utility::Grid3D *gridAsym = new Utility::Grid3D(qGrid,yGrid,qtGrid);
    grid.push_back(gridSym);
    grid.push_back(gridAsym);

    // Loop over all the points for the grids. Should be parallelized to improve speed!!
    for(auto q : qGrid) {
        for(auto y : yGrid) {
            for(auto qt : qtGrid) {
                switch(g) {
                    case Grids::Tot:
                        resumResult = resum.GetResummation(q,qt,y);
                        asymResult = asym.GetAsymptotic(q,qt,y);
                        output << q << "  " << qt << "  " << y << "  ";
                        for(auto r : resumResult) output << r << "  ";
                        for(auto a : asymResult) output << a << "  ";
                        output << std::endl;
                        break;
                    case Grids::Resum:
                        resumResult = resum.GetResummation(q,qt,y);
                        output << q << "  " << qt << "  " << y << "  ";
                        for(auto r : resumResult) output << r << "  ";
                        output << std::endl;
                        std::cout << q << "  " << qt << "  " << y << "  ";
                        for(auto r : resumResult) std::cout << r << "  ";
                        std::cout << std::endl;
                        grid[0] -> AddPoint(q,y,qt,resumResult[0]);
                        grid[1] -> AddPoint(q,y,qt,resumResult[1]);
                        break;
                    case Grids::Asym:
                        asymResult = asym.GetAsymptotic(q,qt,y);
                        output << q << "  " << qt << "  " << y << "  ";
                        for(auto a : asymResult) output << a << "  ";
                        output << std::endl;
                        std::cout << q << "  " << qt << "  " << y << "  ";
                        for(auto a : asymResult) std::cout << a << "  ";
                        std::cout << std::endl;
                        grid[0] -> AddPoint(q,y,qt,asymResult[0]);
                        grid[1] -> AddPoint(q,y,qt,asymResult[1]);
                        break;
                    case Grids::DelSig:
                        delSigResult = delSig.GetDeltaSigma(q,qt,y);
                        output << q << "  " << qt << "  " << y << "  ";
                        for(auto d : delSigResult) output << d << "  ";
                        output << std::endl;
                        grid[0] -> AddPoint(q,y,qt,delSigResult[0]);
                        grid[1] -> AddPoint(q,y,qt,delSigResult[1]);
                        break;
                }
            }
        }
    }
}

// Read in the grid points to generate the grid at
std::vector<double> GetVect(std::string filename) {
    std::ifstream input(filename);

    std::vector<double> x_;
    std::string dummy;

    while(std::getline(input,dummy)) {
        x_.push_back(atof(dummy.c_str()));
    }

    input.close();

    return x_;
}

// Write the header in the old resbos format, should update at the end
void WriteHeader(IO::Settings *s, std::ofstream &output, Grids g) {
    int mode;
    switch(g) {
        case Grids::Tot:
            mode = 0;
            break;
        case Grids::Resum:
            mode = 0;
            break;
        case Grids::Asym:
            mode = 2;
            break;
        case Grids::DelSig:
            mode = 1;
            break;
    }

    output << " ecm, ibeam, lto, iproc, iResScheme, fract_n, fCxFCxF, fCxF, fSud, i_pma" << std::endl;
    output << s->GetSetting<double>("ecm") << " 1 " << mode << " 0  0  0  0  0  0" << std::endl;
    output << "ISET, INONPERT, IFLAG_C3, C1, C2, C3, C4, KinCorr" << std::endl;
    output << "11900     4   1      1.12292  1\n 1.12292 1 0" << std::endl;
    output << "MT, MW, MZ, MH, MA" << std::endl;
    output << s->GetSetting<double>("mt") << "  " << s->GetSetting<double>("mw") << "  " << s->GetSetting<double>("mz") << std::endl;
    output << s->GetSetting<double>("mh") << "  0" << std::endl;
    output << "  TYPE_V:   " << s->GetSetting<std::string>("Process") << std::endl;
    output << "bmax,g1,g2,g3,Q0in: " << s->GetSetting<std::string>("bmax") << "  0.181  0.167  0.003  1.55" << std::endl;
    output << " Mass of V,h1,A1,A2,A3,B1,B2,Nf,norder,n_sud_a,n_sud_b,n_wil_c,i_fsr,R" << std::endl;
    output << s->GetSetting<double>("mz") << "  1.12292 1.333333\n 2.30272 -2 1.90086" << std::endl;
    output << "5 " << s->GetSetting<int>("AOrder") << "  " << s->GetSetting<int>("BOrder") << "  " << s->GetSetting<int>("COrder") << " 0  0" << std::endl;
    output << "  Q,qT,y, CSS LO, CSS A3, ASY LO, ASY A3" << std::endl;
}

std::vector<Calc::Variation*> GetVariations(IO::Settings *s, Process::Process *p, Utility::Hoppet *hoppet, Calc::Convolution *conv) {
    std::vector<Calc::Variation*> vars;
    std::vector<Conv> convs = {Conv::C1,Conv::C1P1,Conv::C1P1P1,Conv::C1P2,Conv::C2,Conv::C2P1};
    if(s -> KeyExisits("ScaleVar")) {
        if(!s -> GetSetting<std::string>("ScaleVar").empty()) {
            std::string tmp = s -> GetSetting<std::string>("ScaleVar");
            size_t pos = 0;
            std::vector<std::string> tokens;
            while( (pos = tmp.find(" ")) != std::string::npos) {
                tokens.push_back(tmp.substr(0,pos));
                tmp.erase(0, pos+1);
            }
            tokens.push_back(tmp);
            for(auto token : tokens) {
                if(std::count(token.begin(), token.end(), ',') == 1) {
                    double muF = std::stod(token.substr(0,token.find(",")));
                    double muR = std::stod(token.substr(token.find(",")+1,token.length()));
                    Calc::Convolution *convolution = new Calc::Convolution(*conv);
                    std::string name = "Scale_muF_"+std::to_string(muF)+"_muR_"+std::to_string(muR);
                    convolution->GenerateGrid(Conv::C);
                    Calc::Variation *var = new Calc::Variation(name,convolution);
                    var -> SetScales(muF,muR);
                    vars.push_back(var);
                } else if(std::count(token.begin(), token.end(), ',') == 2) {
                    double C1 = std::stod(token.substr(0,token.find(",")));
                    std::string tmp = token.substr(token.find(",")+1,token.length());
                    double C2 = std::stod(tmp.substr(0,tmp.find(",")));
                    double C3 = std::stod(tmp.substr(tmp.find(",")+1,tmp.length()));
                    Calc::Convolution *convolution = new Calc::Convolution(*conv);
                    convolution -> SetC1C2C3(C1,C2,C3);
                    convolution -> GenerateGrid(Conv::C);
                    std::string name = "Scale_C1_"+std::to_string(C1).substr(0,3)+"_C2_"+std::to_string(C2).substr(0,3)+"_C3_"+std::to_string(C3).substr(0,3);
                    Calc::Variation *var = new Calc::Variation(name,convolution);
                    var -> SetScales(C1,C2,C3);
                    var -> SetPostfix();
                    vars.push_back(var);
                } else throw std::runtime_error("ScaleVar: Invalid form. For asymptotic piece it should be muF, muR. For resummed piece it should be C1,C2,C3.");
            }
        }
    }
    if(s -> KeyExisits("PDFVar")) {
        if(s -> GetSetting<bool>("PDFVar")) {
            for(int i = 1; i < p -> pdf -> nPDFs(); i++) {
                // PDF Initialization
                Utility::PDF* pdf = new Utility::PDF(s->GetSetting<std::string>("PDF"),i,s);
                std::map<std::thread::id,Utility::PDF*> pdfs;
                pool -> GetIDs();
                int nThreads = 4;
                for(int j = 0; j < nThreads; j++) {
                    pdfs[pool->GetID(j)] = new Utility::PDF(s->GetSetting<std::string>("PDF"),i,s);
                }
                pdfs[std::this_thread::get_id()] = pdf;
                // Calculate the needed convolution grids if needed
                Calc::Convolution *convolution = new Calc::Convolution(s->GetSetting<int>("COrder"),p->GetScheme(),p, s);
                std::vector<Conv> convs = {Conv::C1,Conv::C1P1,Conv::C1P1P1,Conv::C1P2,Conv::C2,Conv::C2P1};

                //Check for each grid before generating it. If it exists load it instead
                hoppet -> SwitchSet(pdf -> GetPDF());
                for(auto conv : convs) {
                    if(Calc::CheckGrid(s,conv)) {
                        convolution->SetHoppet(hoppet);
                        convolution->LoadGrid(s,conv);
                    } else {
                        convolution->GenerateGrid(pdfs,hoppet,conv);
                        convolution->SaveGrid(s,conv);
                    }
                }
                convolution->GenerateGrid(pdfs,hoppet,Conv::C);
                std::string name = "PDF_" + std::to_string(i);
                Calc::Variation *var = new Calc::Variation(name,convolution);
                var -> SetScales(QCD::B0,1,QCD::B0);
                var -> SetPDF(i);
                var -> SetPostfix();
                vars.push_back(var);
            }
        }
    }
    hoppet -> SwitchSet(p -> pdf -> GetPDF());
    return vars;
}
