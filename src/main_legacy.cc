//#include "main.hh"
#include <string>
#include <iostream>
#include <fstream>
#include <sstream>
#include <cstdlib>
#include <algorithm>
#include <vector>

#include "error.hh"
#include "grid.hh"
#include "settings.hh"
#include "pdf.hh"
#include "process.hh"

void legacy(std::string jobname);
void readIn(std::ifstream &file, Settings* settings);
void GetNextLine(std::ifstream &file, std::string& line);
void ParseLine(std::string& line, Settings* settings);
std::vector<Grid*> InitGrids(Settings *settings);
void RecursiveLoop(std::vector<Grid*> grids, Process* process, int depth);

int main(int argc, char* argv[]) {
    std::string jobname;
    if(argc == 1) jobname = "legacy";
    else if(argc==2) {
        jobname = argv[1];
    } else {
        error(" Invalid command line arguments",cmdLineError);
    }

    legacy(jobname);

    std::cout << " The program has completed. Long live the program!" << std::endl;

    return 0;
}

void legacy(std::string jobname) {
    Settings* settings = new Settings();
    Process* process;
    std::vector<Grid*> grids;
    std::string infile = jobname+std::string(".in");
    std::ifstream file(infile.c_str());
    if(file.is_open()) {
        readIn(file,settings);
    } else {
        error(" File cannont be opened, check to make sure " + infile + " exists.",fileError);
    }

    PDF* pdf = new PDF(settings);
    grids = InitGrids(settings);

    process = ProcessFactory::Get() -> CreateProcess(settings -> GetProcess());
    if(process == NULL) error(" Invalid process type", processError);
    process -> InitConstants(settings);
    process -> SetPDF(pdf);
    process -> SetC1C4();

    RecursiveLoop(grids, process, grids.size());
}

void RecursiveLoop(std::vector<Grid*> grids, Process* process, int depth) {
    int gridNum = grids.size()-depth;
    for(int i = grids[gridNum] -> GetMin(); i <= grids[gridNum] -> GetMax(); i++){
        process -> AddPoint(grids[gridNum] -> GetName(), grids[gridNum] -> GetPoint(i));
        if(depth == 1) {
            process -> CalcXSect();
			process -> PrintXSect();
        } else {
            RecursiveLoop(grids, process, --depth);
        }
    }
}

void readIn(std::ifstream &file, Settings* settings){
	
    settings -> SetDefaults();
	

    std::string var;

    while(!file.eof()) {
        GetNextLine(file,var);
        if(var.length() != 0) ParseLine(var, settings);
    }
}

void GetNextLine(std::ifstream& file, std::string& line) {
    for(;;) {
        std::getline(file,line);

        if(file.good()) {
            if(line.length() > 0 && line[0] != '#')
                break;
        } else {
            line.clear();
            break;
        }
    }
}

void ParseLine(std::string& line, Settings* settings) {
    std::string tmp=line;
    std::transform(tmp.begin(), tmp.end(), tmp.begin(), toupper);
    int endComment=line.length();

    if(tmp.find("=",0)==tmp.npos) {
        std::cout << " WARNING: INVALID LINE!!\n" << tmp << " WAS SKIPPED!\n" << std::endl;
        return;
    }
    if(tmp.find("#",0)!=tmp.npos){
        endComment = tmp.find("#",0);
        tmp = tmp.substr(0,endComment);
    }

    tmp = tmp.substr(0,tmp.find("=",0));
    line = line.substr(tmp.length()+1,endComment-1-tmp.length());

    if(tmp == "BEAM") settings -> SetBeam(line);
    else if(tmp == "FRACTN") settings -> SetFractN(line);
    else if(tmp == "KINCORR") settings -> SetKinCorr(line);
    else if(tmp == "RESUMTYPE") settings -> SetResumType(line);
    else if(tmp == "ECM") settings -> SetECM(line);
    else if(tmp == "LTO") settings -> SetLTO(line);
    else if(tmp == "IFAST") settings -> SetFast(line);
    else if(tmp == "MT") settings -> SetMass(line, 6);
    else if(tmp == "MW") settings -> SetMass(line, 24);
    else if(tmp == "MZ") settings -> SetMass(line, 23);
    else if(tmp == "MH") settings -> SetMass(line, 25);
    else if(tmp == "MA") settings -> SetMass(line, 22);
    else if(tmp == "PROCESS") settings -> SetProcess(line);
    else if(tmp == "PDF") settings -> SetPDF(line);
    else if(tmp == "IPION") settings -> SetPion(line);
    else if(tmp == "IRUNMASS") settings -> SetRunMass(line);
    else if(tmp == "IMODEL") settings -> SetModel(line);
    else if(tmp == "INONPERT") settings -> SetNonPert(line);
    else if(tmp == "CFNS") settings -> SetCFlags(line);
    else if(tmp == "A") settings -> SetA(line);
    else if(tmp == "B") settings -> SetB(line);
    else if(tmp == "C") settings -> SetC(line);
    else if(tmp == "FSR") settings -> SetFSR(line);
    else if(tmp == "R") settings -> SetR(line);
    else if(tmp == "PDFFILE") settings -> SetPDFFile(line);
    else if(tmp == "MU") settings -> SetMass(line, 2);
    else if(tmp == "MD") settings -> SetMass(line, 1);
    else if(tmp == "MC") settings -> SetMass(line, 4);
    else if(tmp == "MS") settings -> SetMass(line, 3);
    else if(tmp == "MB") settings -> SetMass(line, 5);
    else if(tmp == "BMAX") settings -> SetBMax(line);
    else if(tmp == "IPROC") settings -> SetProc(line);
    else if(tmp == "QGRID") settings -> SetGrid(line, 1);
    else if(tmp == "QTGRID") settings -> SetGrid(line, 2);
    else if(tmp == "YGRID") settings -> SetGrid(line, 3);
    else if(tmp == "Y2GRID") settings -> SetGrid(line, 4);
    else if(tmp == "G1") settings -> SetG(line, 1);
    else if(tmp == "G2") settings -> SetG(line, 2);
    else if(tmp == "G3") settings -> SetG(line, 3);
    else if(tmp == "Q0") settings -> SetQ0(line);
    else if(tmp == "NGAG") settings -> SetNGAG(line);
    else if(tmp == "QMIN") settings -> SetMin(line, 1);
    else if(tmp == "QMAX") settings -> SetMax(line, 1);
    else if(tmp == "QSTEP") settings -> SetStep(line, 1);
    else if(tmp == "QTMIN") settings -> SetMin(line, 2);
    else if(tmp == "QTMAX") settings -> SetMax(line, 2);
    else if(tmp == "QTSTEP") settings -> SetStep(line, 2);
    else if(tmp == "YMIN") settings -> SetMin(line, 3);  
    else if(tmp == "YMAX") settings -> SetMax(line, 3);
    else if(tmp == "YSTEP") settings -> SetStep(line, 3);
    else if(tmp == "Y2MIN") settings -> SetMin(line, 4);
    else if(tmp == "Y2MAX") settings -> SetMax(line, 4);
    else if(tmp == "Y2STEP") settings -> SetStep(line, 4);
}


std::vector<Grid*> InitGrids(Settings *s) {
    std::vector<Grid*> grids;

    std::ifstream qGrid(s->GetQGrid().c_str());
    if(qGrid.is_open()) {
        std::cout << " Reading Q values from " << s->GetQGrid() << std::endl;
        Grid* grid = new Grid(qGrid, "Q", s->GetQMin(), s->GetQMax(), s->GetQStep());
        grids.push_back(grid);
    } else {
        error(" Cannot find QGrid", gridError);
    }

    std::ifstream qtGrid(s->GetQtGrid().c_str());
    if(qtGrid.is_open()) {
        std::cout << " Reading Qt values from " << s->GetQtGrid() << std::endl;
        Grid* grid = new Grid(qtGrid, "Qt", s->GetQtMin(), s->GetQtMax(), s->GetQtStep());
        grids.push_back(grid);
    } else {
        error(" Cannot find QtGrid", gridError);
    }

    std::ifstream yGrid(s->GetYGrid().c_str());
    if(yGrid.is_open()) {
        std::cout << " Reading Y values from " << s->GetYGrid() << std::endl;
        Grid* grid = new Grid(yGrid, "Y", s->GetYMin(), s->GetYMax(), s->GetYStep());
        grids.push_back(grid);
    } else {
        error(" Cannot find YGrid", gridError);
    }

    if(s->GetProcess().find("J",0)!=s->GetProcess().npos){
        std::ifstream y2Grid(s->GetY2Grid().c_str());
        if(y2Grid.is_open()) {
            std::cout << " Reading Y2 values from " << s->GetY2Grid() << std::endl;
            Grid* grid = new Grid(y2Grid, "Y2", s->GetY2Min(), s->GetY2Max(), s->GetY2Step());
            grids.push_back(grid);
        } else {
            error(" Cannot find Y2Grid", gridError);
        }
    }

    return grids;
}
