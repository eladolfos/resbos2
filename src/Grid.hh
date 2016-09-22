#ifndef GRID_HH
#define GRID_HH

#include <vector>
#include <string>
#include <iostream>
#include <fstream>
#include <map>

template <typename T>
class Grid {
    public:
        Grid();
        void Save(std::string name);
        void Read(std::string name);
        T GetPoint(double Q, double Qt, double Y) {return grid[Q][Qt][Y];};
        void AddPoint(double Q, double Qt, double Y, T value) {grid[Q][Qt][Y] = value;};
    private:
        std::map<double,std::map<double,std::map<double,T>>> grid;
};

#endif

