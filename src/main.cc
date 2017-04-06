/********************************************************************************************************************************************************
 *                                                                            /////////////////////                                                     *
 * RRRRRRRRRRRRRRRRR                                        BBBBBBBBBBBBBBBBB  //////////////////                                   222222222222222     *
 * R::::::::::::::::R                                       B::::::::::::::::B  //////////////                                     2:::::::::::::::22   *
 * R::::::RRRRRR:::::R                                      B::::::BBBBBB:::::B  //////////                                        2::::::222222:::::2  *
 * RR:::::R     R:::::R                                     BB:::::B     B:::::B ///////                                           2222222     2:::::2  *
 *  R::::R     R:::::R    eeeeeeeeeeee        ssssssssss     B::::B     B:::::B   ooooooooooo       ssssssssss                                2:::::2   *
 *  R::::R     R:::::R  ee::::::::::::ee    ss::::::::::s    B::::B     B:::::B oo:::::::::::oo   ss::::::::::s                               2:::::2   * 
 *  R::::RRRRRR:::::R  e::::::eeeee:::::eess:::::::::::::s   B::::BBBBBB:::::B o:::::::::::::::oss:::::::::::::s                           2222::::2    * 
 *  R:::::::::::::RR  e::::::e     e:::::es::::::ssss:::::s  B:::::::::::::BB  o:::::ooooo:::::os::::::ssss:::::s ---------------     22222::::::22     * 
 *  R::::RRRRRR:::::R e:::::::eeeee::::::e s:::::s  ssssss   B::::BBBBBB:::::B o::::o     o::::o s:::::s  ssssss  -:::::::::::::-   22::::::::222       * 
 *  R::::R     R:::::Re:::::::::::::::::e    s::::::s        B::::B     B:::::Bo::::o     o::::o   s::::::s       ---------------  2:::::22222          * 
 *  R::::R     R:::::Re::::::eeeeeeeeeee        s::::::s     B::::B     B:::::Bo::::o     o::::o      s::::::s                    2:::::2               * 
 *  R::::R     R:::::Re:::::::e           ssssss   s:::::s   B::::B     B:::::Bo::::o     o::::ossssss   s:::::s                  2:::::2               * 
 * RR:::::R     R:::::Re::::::::e          s:::::ssss::::::sBB:::::BBBBBB::::::Bo:::::ooooo:::::os:::::ssss::::::s                 2:::::2       222222 *
 * R::::::R     R:::::R e::::::::eeeeeeee  s::::::::::::::s B:::::::::::::::::B o:::::::::::::::os::::::::::::::s                  2::::::2222222:::::2 *
 * R::::::R     R:::::R  ee:::::::::::::e   s:::::::::::ss  B::::::::::::::::B   oo:::::::::::oo  s:::::::::::ss                   2::::::::::::::::::2 *
 * RRRRRRRR     RRRRRRR    eeeeeeeeeeeeee    sssssssssss    BBBBBBBBBBBBBBBBB      ooooooooooo     sssssssssss                     22222222222222222222 *
 *                                                                        ////                                                                          *
 *                                                                        //                                                                            * 
 *                                                                        /                                                                             *
 *                              -------------------->--------------------*--------------------<--------------------                                     *
 *                                                                      /                                                                               *
 *                                                                     /                                                                                *
 *                                                                   . |                                                                                *
 *                                                                  .  |                                                                                *
 *                                                                .    |                                                                                *
 *                                                              .      |                                                                                *
 *                                                                                                                                                      *
 ********************************************************************************************************************************************************
 ********************************************************************************************************************************************************
 *******************************************************                                 ****************************************************************
 *******************************************************            ResBos-2             ****************************************************************
 *******************************************************         Version: 2.0.0          ****************************************************************
 *******************************************************                                 ****************************************************************
 ********************************************************************************************************************************************************/

#include "Error.hh"
#include "Pdf.hh"
#include "Process.hh"
#include "ProcessFactory.hh"
#include "Resbos.hh"
#include "Log.hh"
#include "Root.hh"
#include "Settings.hh"
#include "Vegas.hh"
#include "LevinMethod.hh"
#include "HoppetInterface.hh"

#include "Fit.hh"

#include "Utility.hh"

#define ZETA3 1.2020569031595942854
int main(int argv, char* argc[]) {
    // I/O Variables
    std::string cutFile, outfile, weight, rootfile, modelFile, processFile;
    std::ofstream output;
    std::ifstream in;
    LOGGER::teestream out(std::cout, output);

    // Program settings
    Settings *settings;
    Process *process;

    // ROOT Options
    TFile *rootout;

    if(argv < 2) {
        // Default config file to be used
        processFile = "resbos.config";
        modelFile = "standard.dat";
        cutFile = "cuts.dat";
        outfile = "resbos.out";
        weight = "weights.dat";
        rootfile = "resbos.root";
    } else if(argv == 2) {
        // Allow the user to run with a different named config file from the command line
        std::string prefix = std::string(argc[1]);
        processFile = prefix+".config";
        modelFile = "standard_"+prefix+".dat";
        cutFile = "cuts_"+prefix+".dat";
        outfile = prefix+".out";
        weight = prefix+"_wgt.dat";
        rootfile = prefix+".root";
    } else {
        throw std::runtime_error("ResBos: Too many arguments");
    }

    // Initialize the settings class based on the user input files
    std::vector<std::string> cfgFiles = {processFile, cutFile, modelFile};
    settings = new Settings(cfgFiles);

    // Determine if we are preforming the non-perturbative fit or not
    if(settings -> GetSetting<std::string>("Mode") == "MCFull"){
        // PDF Initialization
        PDF* pdf = new PDF(settings);
   
        // Process Initialization
        process = ProcessFactory::Get() -> CreateProcess(settings->GetSetting<std::string>("Process"));
        if(process == NULL) throw std::runtime_error("Process: Invalid process type");
        process -> SetScheme(settings -> GetSetting<std::string>("Scheme"));
        process -> fitting = false;
        process -> RunMode = "MCFull";

        process -> Initialize(settings);
        process -> SetProcessType();
        process -> ABSetup();
        process -> InitSudGrid();
        process -> SetPDF(pdf);
        process -> SetWriteGridCxF(false);

        // Initialize Hoppet for the convolutions with the splitting kernels
		HoppetStart(process);

// For testing Hoppet
//        std::map<int,double > f111,f12,f21,f3;
//		f111 = GetConvolution(91.18,0.01,1,1,1);
//		std::cout << f111[0] << std::endl;
//		f12 = GetConvolution(91.18,0.01,0,1,2);
//		f21 = GetConvolution(91.18,0.01,0,2,1);
//		f3 = GetConvolution(91.18,0.01,0,0,3);
//        for(int i = -6; i < 7; i++) {
//		    std::cout << f12[i] << "\t" << f21[i] << "\t" << f3[i] << std::endl;
//        }
        auto boundSxF = std::function<double(double)>(std::bind(&Process::SxF,process,2,0.01,90,std::placeholders::_1));
        Integrate SxFInt(boundSxF);
        double alpi = process -> pdf -> Alpi(90);
        std::cout << SxFInt.AdaptiveIntegrate(0.01, 1,1E-16,1E-4,0)/alpi/alpi+log(1-0.01)*process->pdf->Apdf(2,0.01,90) << std::endl;
        std::cout << process -> P1ConvF(2,0.01139852499,90.00) << std::endl;
        std::cout << process -> P1P1ConvF(2,0.01139852499,90.00) << std::endl;
        std::cout << process -> P1P1ConvF(-2,0.01139852499,90.00) << std::endl;
        std::cout << process -> P2ConvF(2,0.01139852499,90.00) << std::endl;
        std::cout << process -> P2ConvF(-2,0.01139852499,90.00) << std::endl;
        std::cout << process -> P1P1P1ConvF(2,0.01139852499,90.00) << std::endl;
        std::cout << process -> P1P1P1ConvF(-2,0.01139852499,90.00) << std::endl;
        std::cout << process -> C1ConvF(2,0.01139852499,90.00) << std::endl;
        std::cout << process -> C1ConvF(-2,0.01139852499,90.00) << std::endl;
        std::cout << process -> C1P1ConvF(2,0.01139852499,90.00) << std::endl;
        std::cout << process -> C1P1ConvF(-2,0.01139852499,90.00) << std::endl;
        std::cout << process -> C1P1P1ConvF(2,0.01139852499,90.00) << std::endl;
        std::cout << process -> C1P1P1ConvF(-2,0.01139852499,90.00) << std::endl;
        std::cout << process -> P2P1ConvF(2,0.01139852499,90.00) << std::endl;
        std::cout << process -> P2P1ConvF(-2,0.01139852499,90.00) << std::endl;
        std::cout << process -> P1P2ConvF(2,0.01139852499,90.00) << std::endl;
        std::cout << process -> P1P2ConvF(-2,0.01139852499,90.00) << std::endl;
        std::cout << process -> C2ConvF(2,0.01139852499,90.00) << std::endl;
        std::cout << process -> C2ConvF(-2,0.01139852499,90.00) << std::endl;
        std::cout << process -> P3ConvF(2,0.01139852499,90.00) << std::endl;
        std::cout << process -> P3ConvF(-2,0.01139852499,90.00) << std::endl;
        std::cout << process -> C2P1ConvF(2,0.01139852499,90.00) << std::endl;
        std::cout << process -> C2P1ConvF(-2,0.01139852499,90.00) << std::endl;
        std::cout << process -> C1P2ConvF(2,0.01139852499,90.00) << std::endl;
        std::cout << process -> C1P2ConvF(-2,0.01139852499,90.00) << std::endl;
        double fpdf=0;
        double z=0.01139852499;
        int pid = 2;
        double muF = 90;
        for(int i = -5; i <= 5; i++){
            if(std::abs(i) == std::abs(pid) || i == 0) continue;
            fpdf += process -> P1ConvF(i,z,muF);
        }
        std::cout << fpdf << std::endl;

// For testing Asymptotic and Fixed Order Piece
        // Generate C^(2)xFGrid to improve calculation speed for Asymptotic and Fixed Order Pieces
        std::cout << "Generating the C^(2)xFGrid to improve calcution speed. This may take a few minutes. Please wait..." << std::endl;
        std::chrono::time_point<std::chrono::system_clock> start, end; //used for calculating the time for each iteration
        std::chrono::duration<double> elapsedTime;
        start = std::chrono::system_clock::now();
        process -> InitC2xFGrid();
        end = std::chrono::system_clock::now();
        elapsedTime = end-start;
        std::cout << "C^(2)xFGrid generation complete. Took " << elapsedTime.count() << " seconds." << std::endl;
        process -> testAsym();
        exit(-1);
        process -> testFixedOrder();
//        process -> WriteGrid(settings,1);

        // Generate CxFGrid to improve calculation speed later
        std::cout << "Generating the CxFGrid to improve calcution speed. This may take a few minutes. Please wait..." << std::endl;
        start = std::chrono::system_clock::now();
        process -> InitCxFGrid();
        end = std::chrono::system_clock::now();
        elapsedTime = end-start;
        std::cout << "CxFGrid generation complete. Took " << elapsedTime.count() << " seconds." << std::endl;
        process -> TestQt();

// For printing out a test grid in Q, q_T and y
        process -> WriteGrid(settings,0);
        exit(-1);


        // Initialize particles for storage of output (WILL BE CHANGED!!)
        std::vector<int> PID = {23,11,-11};
        process -> SetPID(PID);

//        // Find Crossing Grid
//        std::cout << "Calculating Crossing points for W+Y and Pert Piece to preform proper matching. This may take a few minutes. Please wait..." << std::endl;
//        start = std::chrono::system_clock::now();
//        process -> InitCrossingGrid(settings);
//        end = std::chrono::system_clock::now();
//        std::cout << std::endl;
//
//        elapsedTime = end-start;
//        std::cout << "Crossing point generation complete. Took " << elapsedTime.count() << " seconds." << std::endl;

        // ROOT Initialization
        ROOT::RootOutput *rootOut = new ROOT::RootOutput(rootfile);
        process -> SetROOT(rootOut);
        process -> GetROOT() -> AddProcessInfo(process);
        process -> SetWriteRoot(false);

        // VEGAS Initialization
        Vegas v(process -> GetNDim(), settings -> GetSetting<int>("iseed"), settings -> GetSetting<int>("itmax1"), settings -> GetSetting<int>("ncall1"));
        v.SetRange(process -> GetRangeLow(settings), process -> GetRangeHigh(settings));
        v.VEGAS(process -> GetXSect()); 
        process -> SetWriteRoot(true);
        v.init = 1;
        v.itmx = settings -> GetSetting<int>("itmax2");
        v.SetNCalls(settings -> GetSetting<int>("ncall2"));
        v.VEGAS(process -> GetXSect());

        // Save and close root files
        process -> GetROOT() -> CloseROOT();

    } else if(settings -> GetSetting<std::string>("Mode") == "Fit") {
        // Preforming non-perturbative fit
        int nparm = 12;
        std::vector<std::string> Names, parName;
        Names.push_back("ptE288200");
        Names.push_back("ptE288300");
        Names.push_back("ptE288400");
        Names.push_back("ptE605");
        Names.push_back("ptR209");
        Names.push_back("ptD0z1");
        Names.push_back("ptD0z2");
        Names.push_back("ptCDFz1");
        Names.push_back("ptCDFz2");
//        Names.push_back("ptATLAS");
        Names.push_back("ptATLAS8");
//        Names.push_back("ptCMS");
//        Names.push_back("ptCMS8");
        std::vector<double> parms, stepSize, min, max;

        std::string gees = settings -> GetSetting<std::string>("g");
        std::stringstream ss(gees);
        double i;
        while( ss >> i) {
            parms.push_back(i);
            if(ss.peek() == ',' || ss.peek() == ' ') ss.ignore();
        }

        std::string Norms = settings -> GetSetting<std::string>("Norms");
        std::stringstream ss2(Norms);
        double j;
        while( ss2 >> j) {
            parms.push_back(j);
            if(ss2.peek() == ',' || ss2.peek() == ' ') ss2.ignore();
        }

        std::string gerrors = settings -> GetSetting<std::string>("gerror");
        std::cout << gerrors << std::endl;
        std::stringstream sserror(gerrors);
        double k;
        while( sserror >> k) {
            stepSize.push_back(k);
            if(sserror.peek() == ',' || sserror.peek() == ' ') sserror.ignore();
        }

        for(int iParm = 0; iParm < 3; iParm++) {
            min.push_back(-2.0);
            max.push_back(3.0);
        }

        for(int iParm = 3; iParm < nparm; iParm++) {
            stepSize.push_back(0.999*parms[iParm]);
            min.push_back(-2.0);
            max.push_back(3.0);
        }

        parName.push_back("g1");
        parName.push_back("g2");
        parName.push_back("g3");
        parName.push_back("N1");
        parName.push_back("N2");
        parName.push_back("N3");
        parName.push_back("N4");
        parName.push_back("N5");
        parName.push_back("N6");
        parName.push_back("N7");
        parName.push_back("N8");
        parName.push_back("N9");

        
        FitNonPert(nparm, Names, settings, parms, stepSize, min, max, parName);

    } else if(settings -> GetSetting<std::string>("Mode") == "Grid") {
        // PDF Initialization
        PDF* pdf = new PDF(settings);
   
        // Process Initialization
        process = ProcessFactory::Get() -> CreateProcess(settings->GetSetting<std::string>("Process"));
        if(process == NULL) throw std::runtime_error("Process: Invalid process type");
        process -> SetScheme(settings -> GetSetting<std::string>("Scheme"));
        process -> fitting = false;
        process -> RunMode = "Grid";

        process -> Initialize(settings);
        process -> SetProcessType();
        process -> ABSetup();
        process -> InitSudGrid();
        process -> SetPDF(pdf);

        // Check if the grid is to be read in, and if so what the name of the grid is
        if(settings -> GetSetting<std::string>("ReadGrid") == "true") {
            std::string name = settings -> GetSetting<std::string>("GridName");
            process -> InitGrid(name);
        } else {
            // Generate CxFGrid to improve calculation speed later
            std::cout << "Generating the CxFGrid to improve calcution speed. This may take a few minutes. Please wait..." << std::endl;
            std::chrono::time_point<std::chrono::system_clock> start, end; //used for calculating the time for each iteration
            std::chrono::duration<double> elapsedTime;
            start = std::chrono::system_clock::now();
            process -> InitCxFGrid();
            end = std::chrono::system_clock::now();
            elapsedTime = end-start;
            std::cout << "CxFGrid generation complete. Took " << elapsedTime.count() << " seconds." << std::endl;

            // Create the grid
            std::vector<double> Qval = ReadInput(settings->GetSetting<std::string>("QGrid"));
            std::vector<double> Qtval = ReadInput(settings->GetSetting<std::string>("QtGrid"));
            std::vector<double> Yval = ReadInput(settings->GetSetting<std::string>("YGrid"));
            process -> InitGrid(Qval,Qtval,Yval);   
            // Save grid if asked to be saved
            if(settings -> GetSetting<std::string>("SaveGrid") == "true") {
                if(settings -> KeyExisits("GridName")) process -> SaveGrid(settings -> GetSetting<std::string>("GridName"));
                else process -> SaveGrid();
            }
        }

        // Initialize particles for storage of output (WILL BE CHANGED!!)
        std::vector<int> PID = {11,-11};
        process -> SetPID(PID);

        // Find Crossing Grid
        std::cout << "Calculating Crossing points for W+Y and Pert Piece to preform proper matching. This may take a few minutes. Please wait..." << std::endl;
        std::chrono::time_point<std::chrono::system_clock> start, end; //used for calculating the time for each iteration
        std::chrono::duration<double> elapsedTime;
        start = std::chrono::system_clock::now();
        process -> InitCrossingGrid(settings);
        end = std::chrono::system_clock::now();
        std::cout << std::endl;

        elapsedTime = end-start;
        std::cout << "Crossing point generation complete. Took " << elapsedTime.count() << " seconds." << std::endl;

        // ROOT Initialization
        ROOT::RootOutput *rootOut = new ROOT::RootOutput(rootfile);
        process -> SetROOT(rootOut);
        process -> GetROOT() -> AddProcessInfo(process);

        // VEGAS Initialization
        Vegas v(process -> GetNDim(), settings -> GetSetting<int>("iseed"), settings -> GetSetting<int>("itmax1"), settings -> GetSetting<int>("ncall1"));
        v.SetRange(process -> GetRangeLow(settings), process -> GetRangeHigh(settings));
        v.VEGAS(process -> GetXSect()); 

        // Save and close root files
        process -> GetROOT() -> CloseROOT();
        
    } else {
        throw std::runtime_error("Error: Running mode " + settings -> GetSetting<std::string>("Mode") + " does not exist");
    }



    return 0;
}
