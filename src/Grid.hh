#ifndef GRID_HH
#define GRID_HH

#include <vector>
#include <string>
#include <iostream>
#include <fstream>
#include <map>

#include "TString.h"

// Class needed to store all the information needed to store a grid as a root file
class Grid {
    public:
        Grid();
        void Save(std::string name);
        void Save(TString name);
        void Read(std::string name);
        std::vector<double> GetPoint(double Q, double Qt, double Y) {return grid[Q][Qt][Y];};
        void AddPoint(double Q, double Qt, double Y, std::vector<double> value) {grid[Q][Qt][Y] = value;};
    private:
        std::map<double,std::map<double,std::map<double,std::vector<double>>>> grid;
};

#endif

