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

int main(int argv, char* argc[]) {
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
    process = ProcessFactory::Get() -> CreateProcess("DY");
    if(process == NULL) throw std::runtime_error("Invalid process type");
//    process -> InitConstants(settings);
    process -> SetPDF(pdf);
    std::cout << process -> METest() << std::endl;
//    process -> SetC1C4();
    std::map<std::string,double> coef = process -> ABSetup(PartType::qq, 5);
    process -> TestAB(coef);
    std::cout << process -> Resum(90.0,0.0911,0) << std::endl;
    std::cout << process -> Resum(90.0,3.0160,0) << std::endl;
    std::cout << process -> Resum(90.0,27.2200,0) << std::endl;
    std::cout << process -> Resum(90.0,110.000,0) << std::endl;
    std::cout << process -> Pert(90.0,0.0911,0) << std::endl;
    std::cout << process -> Pert(90.0,3.0160,0) << std::endl;
    std::cout << process -> Pert(90.0,27.2200,0) << std::endl;
    std::cout << process -> Pert(90.0,110.000,0) << std::endl;
    std::cout << process -> Asym(90.0,0.0911,0) << std::endl;
    std::cout << process -> Asym(90.0,3.0160,0) << std::endl;
    std::cout << process -> Asym(90.0,27.2200,0) << std::endl;
    std::cout << process -> Asym(90.0,110.000,0) << std::endl;
    

    delete settings;
    delete process;

    return 0;
}
