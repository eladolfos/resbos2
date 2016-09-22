#include "Grid.hh"
#include "TFile.h"
#include "TNtuple.h"

template <typename T>
void Grid<T>::Save(std::string name) {
    std::cout << "Writing out grid file to " << name << "..." << std::flush;
    TFile *f = new TFile(name.c_str(),"RECREATE",name.c_str(),5);
    TNtuple *ntuple = new TNtuple("Grid","Grid Values","Q:Qt:Y:Values");
    for(auto itQ = grid.begin(); itQ != grid.end(); itQ++) {
        for(auto itQt = itQ -> second.begin(); itQt != itQ -> second.end(); itQt++) {
            for(auto itY = itQt -> second.begin(); itY != itQt -> second.end(); itY++) {
                ntuple -> Fill(itQ->first,itQt->first,itY->first,itY->second);
            }
        }
    }
    f -> Write();
    f -> Close();
    std::cout << "Done" << std::endl;
}

template <typename T>
void Grid<T>::Read(std::string name) {
    std::cout << "Reading in grid file from " << name << "..." << std::flush;
    TFile *f = new TFile(name.c_str(),"READONLY",name.c_str(),5);
    TNtuple *ntuple = (TNtuple*) f -> Get("Grid");
    double Q, Qt, Y;
    T Value;

    ntuple -> SetBranchAddress("Q",&Q);
    ntuple -> SetBranchAddress("Qt",&Qt);
    ntuple -> SetBranchAddress("Y",&Y);
    ntuple -> SetBranchAddress("Values",&Value);

    int nentries = ntuple -> GetEntries();
    for(int i = 0; i < nentries; i++) {
        ntuple -> GetEntry(i);
        AddPoint(Q,Qt,Y,Value);
    }

    f -> Close();
    std::cout << "Done" << std::endl;
}
