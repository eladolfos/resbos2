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
#include "Settings.hh"
#include "Pdf.hh"
#include "Process.hh"
#include "ProcessFactory.hh"
#include "Resbos.hh"
#include "Log.hh"
#include "Root.hh"

#include "Fit.hh"

int main(int argv, char* argc[]) {

    PDF* pdf3 = new PDF("CT10nnlo");
//    process = ProcessFactory::Get() -> CreateProcess(settings -> GetProcess());
    Process *process2 = ProcessFactory::Get() -> CreateProcess("A0");
    if(process2 == NULL) throw std::runtime_error("Invalid process type");
    process2 -> SetProcessType();
//    process -> InitConstants(settings);
    process2 -> SetPDF(pdf3);
    std::vector<double> FitPoint = {4,0.1,0.4};
    std::vector<double> ResumFit, PertFit, AsymFit;
    process2 -> SetAOrder(2);
    process2 -> SetBOrder(1);
    process2 -> SetCOrder(0);
    process2 -> SetHOrder(0);
    process2 -> SetiBeam(-1);
    process2 -> SetECM(19.4);
    process2 -> SetG(0.2,0.8,0.1);
    process2 -> SetBMax(0.5);
    process2 -> SetNonPert(6);
    process2 -> SetFractN(0);
    process2 -> SetQ0(1.55);
    ResumFit = process2 -> Resum(FitPoint); 
    PertFit = process2 -> Pert(FitPoint);
    AsymFit = process2 -> Asym(FitPoint);

    std::cout << ResumFit[0] << "\t" << PertFit[0] << "\t" << AsymFit[0] << std::endl;
    
    int nparm = 10;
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
    int A = 2, B = 1, C = 0, H = 0;
    PDF* pdf2 = new PDF("CT10nnlo");
    std::vector<double> parms, stepSize, min, max;
    parms.push_back(0.2);
    parms.push_back(0.8);
    parms.push_back(0.1);
    for(int i = 3; i < nparm; i++) parms.push_back(1.0);
    for(int i = 0; i < nparm; i++) {
        stepSize.push_back(0.3);
        min.push_back(0.0);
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

    
    FitNonPert(nparm, Names, A, B, C, H, pdf2, parms, stepSize, min, max, parName);


    // I/O Variables
    std::string infile, outfile, weight, rootfile;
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
        infile = "resbos.config";
        outfile = "resbos.out";
        weight = "weights.dat";
        rootfile = "resbos.root";
    } else if(argv == 2) {
        // Allow the user to run with a different named config file from the command line
        std::string prefix = std::string(argc[1]);
        infile = prefix+".config";
        outfile = prefix+".out";
        weight = prefix+"_wgt.dat";
        rootfile = prefix+".root";
    } else {
        throw std::runtime_error("Too many arguments");
    }

    output.open(outfile.c_str());
    if(output.is_open()){
        in.open(infile.c_str());
        if(in.is_open()) {
            settings = new Settings(in,out);
        } else {
            throw std::runtime_error(infile + " could not be opened");
        }
    } else {
        throw std::runtime_error(outfile + " could not be opened");
    }

    // PDF variables
    int initPDF = 0;
//    PDF* pdf = new PDF(settings);
    PDF* pdf = new PDF("CT10nnlo");
//    process = ProcessFactory::Get() -> CreateProcess(settings -> GetProcess());
    process = ProcessFactory::Get() -> CreateProcess("ZU");
    if(process == NULL) throw std::runtime_error("Invalid process type");
    process -> SetProcessType();
//    process -> InitConstants(settings);
    process -> SetPDF(pdf);
    std::cout << process -> METest() << std::endl;
//    process -> SetC1C4();
    std::map<std::string,double> coef = process -> ABSetup(5);
    process -> TestAB(coef);
    std::vector<double> resum1(2), resum2(2), resum3(2), resum4(2);
    std::vector<double> pert1(5), pert2(5), pert3(5), pert4(5);
    std::vector<double> asym1(2), asym2(2), asym3(2), asym4(2);
    std::vector<double> Point1={90.0,0.0911,0}, Point2={90.0,3.0160,0}, Point3={90.0,27.22,0}, Point4={90.0,110,0};
    ROOT::RootOutput rootOut(rootfile);
    process -> SetECM(13000);
    process -> SetiBeam(1);
    process -> SetProcess("ZU");
    process -> SetPDFInfo("CT10nnlo");
    process -> SetAOrder(2);
    process -> SetBOrder(1);
    process -> SetCOrder(0);
    process -> SetHOrder(0);

    rootOut.AddProcessInfo(process);

//    resum1 = process -> Resum(90.0,0.0911,-5);
//    resum2 = process -> Resum(90.0,3.0160,-5);
//    resum3 = process -> Resum(90.0,27.2200,-5);
//    resum4 = process -> Resum(90.0,110.000,-5);
//    std::cout << resum1[0] << "\t" << resum1[1] << std::endl;
//    std::cout << resum2[0] << "\t" << resum2[1] << std::endl;
//    std::cout << resum3[0] << "\t" << resum3[1] << std::endl;
//    std::cout << resum4[0] << "\t" << resum4[1] << std::endl;
//    resum1 = process -> Resum(90.0,0.0911,-4);
//    resum2 = process -> Resum(90.0,3.0160,-4);
//    resum3 = process -> Resum(90.0,27.2200,-4);
//    resum4 = process -> Resum(90.0,110.000,-4);
//    std::cout << resum1[0] << "\t" << resum1[1] << std::endl;
//    std::cout << resum2[0] << "\t" << resum2[1] << std::endl;
//    std::cout << resum3[0] << "\t" << resum3[1] << std::endl;
//    std::cout << resum4[0] << "\t" << resum4[1] << std::endl;
//    resum1 = process -> Resum(90.0,0.0911,-3);
//    resum2 = process -> Resum(90.0,3.0160,-3);
//    resum3 = process -> Resum(90.0,27.2200,-3);
//    resum4 = process -> Resum(90.0,110.000,-3);
//    std::cout << resum1[0] << "\t" << resum1[1] << std::endl;
//    std::cout << resum2[0] << "\t" << resum2[1] << std::endl;
//    std::cout << resum3[0] << "\t" << resum3[1] << std::endl;
//    std::cout << resum4[0] << "\t" << resum4[1] << std::endl;
//    resum1 = process -> Resum(90.0,0.0911,-2);
//    resum2 = process -> Resum(90.0,3.0160,-2);
//    resum3 = process -> Resum(90.0,27.2200,-2);
//    resum4 = process -> Resum(90.0,110.000,-2);
//    std::cout << resum1[0] << "\t" << resum1[1] << std::endl;
//    std::cout << resum2[0] << "\t" << resum2[1] << std::endl;
//    std::cout << resum3[0] << "\t" << resum3[1] << std::endl;
//    std::cout << resum4[0] << "\t" << resum4[1] << std::endl;
//    resum1 = process -> Resum(90.0,0.0911,-1);
//    resum2 = process -> Resum(90.0,3.0160,-1);
//    resum3 = process -> Resum(90.0,27.2200,-1);
//    resum4 = process -> Resum(90.0,110.000,-1);
//    std::cout << resum1[0] << "\t" << resum1[1] << std::endl;
//    std::cout << resum2[0] << "\t" << resum2[1] << std::endl;
//    std::cout << resum3[0] << "\t" << resum3[1] << std::endl;
//    std::cout << resum4[0] << "\t" << resum4[1] << std::endl;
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
    std::vector<double> Point1Pert = {-90.0911,0,0,90,0,0,0.355155*8000,0.355155*8000};
    std::vector<double> Point2Pert = {-93.016,0,0,90,0,0,0.355155*8000,0.355155*8000};
    std::vector<double> Point3Pert = {-117.22,0,0,90,0,0,0.355155*8000,0.355155*8000};
    std::vector<double> Point4Pert = {-200,0,0,90,0,0,0.355155*8000,0.355155*8000};
    pert1 = process -> Pert(Point1);
    pert2 = process -> Pert(Point2);
    pert3 = process -> Pert(Point3);
    pert4 = process -> Pert(Point4);
    std::cout << pert1[0] << std::endl;
    std::cout << pert2[0] << std::endl;
    std::cout << pert3[0] << std::endl;
    std::cout << pert4[0] << std::endl;
//    pert1 = process -> Pert(90.0,0.0911,-1);
//    pert2 = process -> Pert(90.0,3.0160,-1);
//    pert3 = process -> Pert(90.0,27.2200,-1);
//    pert4 = process -> Pert(90.0,110.000,-1);
//    std::cout << pert1[0] << "\t" << pert1[3] << "\t" << pert1[1] << "\t" << pert1[2] << "\t" << pert1[4] << std::endl;
//    std::cout << pert2[0] << "\t" << pert2[3] << "\t" << pert2[1] << "\t" << pert2[2] << "\t" << pert2[4] << std::endl;
//    std::cout << pert3[0] << "\t" << pert3[3] << "\t" << pert3[1] << "\t" << pert3[2] << "\t" << pert3[4]  << std::endl;
//    std::cout << pert4[0] << "\t" << pert4[3] << "\t" << pert4[1] << "\t" << pert4[2] << "\t" << pert4[4]  << std::endl;
//    asym1 = process -> Asym(90.0,0.0911,-1);
//    asym2 = process -> Asym(90.0,3.0160,-1);
//    asym3 = process -> Asym(90.0,27.2200,-1);
//    asym4 = process -> Asym(90.0,110.000,-1);
//    std::cout << asym1[0] << "\t" << asym1[1] << std::endl;
//    std::cout << asym2[0] << "\t" << asym2[1] << std::endl;
//    std::cout << asym3[0] << "\t" << asym3[1] << std::endl;
//    std::cout << asym4[0] << "\t" << asym4[1] << std::endl;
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
