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

#include "Fit.hh"

int main(int argv, char* argc[]) {

//    int nparm = 10;
//    std::vector<std::string> Names, parName;
////    Names.push_back("ptE288200");
////    Names.push_back("ptE288300");
////    Names.push_back("ptE288400");
//    Names.push_back("ptE605");
////    Names.push_back("ptR209");
//    Names.push_back("ptD0z1");
//    Names.push_back("ptD0z2");
//    Names.push_back("ptCDFz1");
//    Names.push_back("ptCDFz2");
//    int A = 3, B = 2, C = 1, H = 1;
//    PDF* pdf2 = new PDF("CT10nnlo");
//    std::vector<double> parms, stepSize, min, max;
//    parms.push_back(0.2);
//    parms.push_back(0.8);
//    parms.push_back(0.1);
//    for(int i = 3; i < nparm; i++) parms.push_back(1.0);
//    for(int i = 0; i < nparm; i++) {
//        stepSize.push_back(0.3);
//        min.push_back(0.0);
//        max.push_back(3.0);
//    }
//    parName.push_back("g1");
//    parName.push_back("g2");
//    parName.push_back("g3");
//    parName.push_back("N1");
//    parName.push_back("N2");
//    parName.push_back("N3");
//    parName.push_back("N4");
//    parName.push_back("N5");
//    parName.push_back("N6");
//    parName.push_back("N7");
//
//    
//    FitNonPert(nparm, Names, A, B, C, H, pdf2, parms, stepSize, min, max, parName);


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

    std::vector<std::string> cfgFiles = {processFile, cutFile, modelFile};
    settings = new Settings(cfgFiles);

    // PDF Initialization
    PDF* pdf = new PDF(settings);
   
    // Process Initialization
    process = ProcessFactory::Get() -> CreateProcess(settings->GetSetting<std::string>("Process"));
    if(process == NULL) throw std::runtime_error("Process: Invalid process type");

    process -> SetProcessType();
    process -> Initialize(settings);
    process -> SetPDF(pdf);

    // ROOT Initialization
    ROOT::RootOutput rootOut(rootfile);
    rootOut.AddProcessInfo(process);

    // VEGAS Initialization
    Vegas v(process -> GetNDim(), settings -> GetSetting<int>("iseed"), settings -> GetSetting<int>("itmax1"), settings -> GetSetting<int>("ncall1"));
    v.SetRange(process -> GetRangeLow(settings), process -> GetRangeHigh(settings));
    v.VEGAS(process -> GetXSect()); 

    
    std::vector<double> resum1(2), resum2(2), resum3(2), resum4(2);
    std::vector<double> pert1(5), pert2(5), pert3(5), pert4(5);
    std::vector<double> asym1(2), asym2(2), asym3(2), asym4(2);
    std::vector<double> Point1={90.0,0.0911,0}, Point2={90.0,3.0160,0}, Point3={90.0,27.22,0}, Point4={90.0,110,0};
    resum1 = process -> Resum(Point1);
    resum2 = process -> Resum(Point2);
    resum3 = process -> Resum(Point3);
    resum4 = process -> Resum(Point4);
    std::cout << resum1[0] << "\t" << resum1[1] << std::endl;
    std::cout << resum2[0] << "\t" << resum2[1] << std::endl;
    std::cout << resum3[0] << "\t" << resum3[1] << std::endl;
    std::cout << resum4[0] << "\t" << resum4[1] << std::endl;
    asym1 = process -> Asym(Point1);
    asym2 = process -> Asym(Point2);
    asym3 = process -> Asym(Point3);
    asym4 = process -> Asym(Point4);
    std::cout << asym1[0]  << std::endl;
    std::cout << asym2[0]  << std::endl;
    std::cout << asym3[0]  << std::endl;
    std::cout << asym4[0]  << std::endl;
    pert1 = process -> Pert(Point1);
    pert2 = process -> Pert(Point2);
    pert3 = process -> Pert(Point3);
    pert4 = process -> Pert(Point4);
    std::cout << pert1[0] << std::endl;
    std::cout << pert2[0] << std::endl;
    std::cout << pert3[0] << std::endl;
    std::cout << pert4[0] << std::endl;

    double wgt[7];
    wgt[0] = resum1[0];
    wgt[1] = resum1[1];
    wgt[1] = pert1[0]-asym1[0];
    wgt[3] = pert1[2];
    wgt[4] = pert1[3];
    wgt[5] = pert1[1]-asym1[1];
    wgt[6] = pert1[4];
    for(int i = 0; i < 7; i++) {
        std::cout << wgt[i] << std::endl;
    }
    double point[3];
    point[0] = 90.0;
    point[1] = 0;
    point[2] = 0;

    std::cout << process -> ME(point,wgt) << std::endl;

    std::vector<Particle*> Part(2);
    Part[0] = new Particle(11,0,0,90,90);
    Part[1] = new Particle(-11,0,0,-90,90);
    double totWgt = process -> ME(point, wgt);

    rootOut.AddData(Part,totWgt);

    rootOut.CloseROOT();

    return 0;
}
