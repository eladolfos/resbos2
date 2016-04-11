/****************************************************************************************
*                                                                                       *
*                                             /////                                     *
*           _/_/_/   _/_/_/   _/_/_/   _/_/_/    _/_/     _/_/_/            _/_/_/_/    *
*          _/   _/  _/      _/        _/   _/  _/   _/  _/                _/_/     _/   *
*         _/_/_/   _/_/     _/_/_/   _/_/_/   _/    _/  _/_/_/     _/_/_/      _/_/     *
*        _/   _/  _/             _/ _/    _/ _/     _/       _/   _/_/_/   _/_/         *
*       _/    _/ _/_/_/_/ _/_/_/_/ _/_/_/_/  _/_/_/_/ _/_/_/_/           _/_/_/_/_/_/   *
*                                     ///                                               *
*                                    //                                                 *
*                                   /                                                   *
*                  ------->--------*--------<-------                                    *
*                                 /                                                     *
*                                .|                                                     *
*                               . |                                                     *
*%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%.%%|%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%*
*%%%%%%%%%%%%%%%%%%%%%%                                  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%*
*%%%%%%%%%%%%%%%%%%%%%%             ResBos-2             %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%*
*%%%%%%%%%%%%%%%%%%%%%%                                  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%*
*%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%*
****************************************************************************************/

//ResBos-2 Header
#include "resbos.h"

//Main code that reads in parameters in the infile, and runs the correct version of the
//code.
int main(int argv, char* argc[])
{
    // I/O variables
    std::string infile, outfile, weight, rootfile;
    std::ofstream output;
    std::ifstream in;
    LOGGER::teestream out(std::cout, output);

    // Resummation Mode Variables
    bool CSS;

    // PDF variables
    int initPDF = 0;

    // ROOT Options
    TFile *rootout;

    // Default config file to be used
    if(argv < 2)
    {
        infile="resbos.config";
        outfile="resbos.out";
        weight="weights.dat";
        rootfile="resbos.root";
    }
    // Allow the use to call different config files on the command line
    else if(argv == 2)
    {
        infile=std::string(argc[1])+std::string(".config");
        outfile=std::string(argc[1])+std::string(".out");
        weight=std::string(argc[1])+std::string("_wgt.dat");
        rootfile=std::string(argc[1])+std::string(".root");
    }
    // Invalid option to be used
    else
    {
        error("Too many arguments",1);
    }

    output.open(outfile.c_str());
    if(output.is_open())
    {
        readinfile(out,infile);
    }
    else
    {
        error(outfile + " could not be opened.",2);
    }

//    Settings *settings = new Settings(infile); NEED TO CHANGE!!
    Settings *settings = new Settings();
    settings -> initialize(infile);

    initPDF=PDF::initLHAPDF(settings -> pdf, settings -> errorset);

//        rootout=ROOT::initROOT(rootfile, settings); //NEED TO CHANGE!!

    Grid wGrid(settings -> wGrid, 0);
    MGrid *mGrid = new MGrid();

    wGrid.openFile();
    wGrid.checkSum(out);
    wGrid.preReadIn();
    wGrid.ReadIn(settings, mGrid, out);
    wGrid.closeFile();

    if(settings -> yGrid != "-") {
        Grid yGrid(settings -> yGrid, 1);
        yGrid.openFile();
        yGrid.checkSum(out);
        yGrid.preReadIn();
        yGrid.ReadIn(settings, mGrid, out);
        yGrid.closeFile();
    } else {
        std::cout << " +------------------------------------------+" << std::endl;
        std::cout << " |   Y Piece contribution is NOT included   |" << std::endl;
        std::cout << " +------------------------------------------+" << std::endl;
    }

    if(settings -> NPart == 11) {
        std::cout << " Matching CSS+Y and Pert grids" << std::endl;
        mGrid -> MatchGrids(settings);
    }

    Process *process = ProcessFactory::Get() -> CreateProcess(settings -> boson);
    if(process) { 
        process -> Setup(settings);
        process -> setNDim();
        Vegas v(settings);
        v.Integrate(&*process, 0, std::cout, mGrid);
        v.Update(settings);
        v.Integrate(&*process, 1, std::cout, mGrid);
    } else {
        error("Process does not exist!", 3);
    }

    //ROOT::closeROOT(rootout);
    delete settings;
    delete process;
    //delete rootout;

    return 0;
}

