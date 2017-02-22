#include "Grid.hh"
#include "TFile.h"
#include "TTree.h"

#ifdef __MAKECINT__
#pragma link C++ class vector<double>+;
#endif

Grid::Grid() {};

// Function to save the grid file as a root file 
void Grid::Save(std::string name) {
    std::cout << "Writing out grid file to " << name << "..." << std::flush;
    TFile *f = new TFile(name.c_str(),"RECREATE",name.c_str(),5);
    TTree *tree = new TTree("Grid","Grid Values");
    double Q, Qt, y;
    std::vector<double> Value;
    std::vector<double> *pValue = &Value;
    tree -> Branch("Q",&Q);
    tree -> Branch("Qt",&Qt);
    tree -> Branch("y",&y);
    tree -> Branch("Values",&pValue);
    for(auto itQ = grid.begin(); itQ != grid.end(); itQ++) {
        for(auto itQt = itQ -> second.begin(); itQt != itQ -> second.end(); itQt++) {
            for(auto itY = itQt -> second.begin(); itY != itQt -> second.end(); itY++) {
                Q=itQ -> first;
                Qt = itQt -> first;
                y = itY -> first;
                Value = itY -> second;
                tree -> Fill();
            }
        }
    }
    f -> Write();
    f -> Close();
    std::cout << "Done" << std::endl;
}

// Function to save the grid file as a root file 
void Grid::Save(TString name) {
    std::cout << "Writing out grid file to " << name << "..." << std::flush;
    TFile *f = new TFile(name,"RECREATE",name,5);
    TTree *tree = new TTree("Grid","Grid Values");
    double Q, Qt, y;
    std::vector<double> Value;
    std::vector<double> *pValue = &Value;
    tree -> Branch("Q",&Q);
    tree -> Branch("Qt",&Qt);
    tree -> Branch("y",&y);
    tree -> Branch("Values",&pValue);
    for(auto itQ = grid.begin(); itQ != grid.end(); itQ++) {
        for(auto itQt = itQ -> second.begin(); itQt != itQ -> second.end(); itQt++) {
            for(auto itY = itQt -> second.begin(); itY != itQt -> second.end(); itY++) {
                Q=itQ -> first;
                Qt = itQt -> first;
                y = itY -> first;
                Value = itY -> second;
                tree -> Fill();
            }
        }
    }
    f -> Write();
    f -> Close();
    std::cout << "Done" << std::endl;
}

// Function to read the grid file from a root file 
void Grid::Read(std::string name) {
    std::cout << "Reading in grid file from " << name << "..." << std::flush;
    TFile *f = new TFile(name.c_str(),"READONLY",name.c_str(),5);
    TTree *tree = (TTree*) f -> Get("Grid");
    double Q, Qt, Y;
    std::vector<double> Value;
    std::vector<double> *pValue = &Value;

    tree -> SetBranchAddress("Q",&Q);
    tree -> SetBranchAddress("Qt",&Qt);
    tree -> SetBranchAddress("y",&Y);
    tree -> SetBranchAddress("Values",&pValue);

    int nentries = tree -> GetEntries();
    for(int i = 0; i < nentries; i++) {
        tree -> GetEntry(i);
        AddPoint(Q,Qt,Y,Value);
    }

    f -> Close();
    std::cout << "Done" << std::endl;
}
