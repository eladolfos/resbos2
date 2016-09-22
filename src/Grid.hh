#ifndef GRID_HH
#define GRID_HH

#include <vector>
#include <string>
#include <iostream>
#include <fstream>

class Grid {
    public:
        Grid(std::ifstream &file, std::string name, int min, int max, int step);
        int GetMin() {return min;};
        int GetMax() {return max;};
        int GetStep() {return step;};
        std::string GetName() {return name;};
        double GetPoint(int i) {return points[i];};
        void StoreGrid(std::string output);
    private:
        std::vector<double> points;
        std::string name;
        int length, min, max, step;
};

#endif

