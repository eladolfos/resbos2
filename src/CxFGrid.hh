#ifndef CXFGRID_HH
#define CXFGRID_HH

#include <vector>
#include <map>
#include <cstdlib>
#include <cmath>
#include <iostream>
#include <fstream>

typedef std::map<double,std::map<double,double>> Grid2D;
typedef std::map<double,double> Grid1D;

class CxFGrid {
    // Class used to store a 2-dimensional grid, mainly for CxF values, but can be used in other situations as well.
    // Contains methods to preform interpolation to obtain the values in between grid points.
    // Currently, there is no method to extrapolate to outside the grid
    public:
        void inline AddEntry(double x, double b, double CxF) {CxFGrid[x][b] = x*CxF;};
        double GetEntry(double x, double b) {return CxFGrid[x][b];};
        double GetPoint(double x, double b, int xOrder, int bOrder);
        void WriteGrid(std::string filename);
        void ReadGrid(std::string filename);
        bool GridFile();
        int GetFlavor() {return flavor;};
        void SetFlavor(int k) {flavor = k;};
    private:
        bool gridFile;
        Grid2D CxFGrid;
        double Polint(std::vector<double> _x, std::vector<double> _y, int n, double x);
        int flavor;
};

#endif
