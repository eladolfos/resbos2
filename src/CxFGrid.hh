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
    public:
        void inline AddEntry(double x, double b, double CxF) {CxFGrid[x][b] = CxF;};
        double GetEntry(double x, double b) {return CxFGrid[x][b];};
        double GetPoint(double x, double b, int xOrder, int bOrder);
        void WriteGrid(std::string filename);
        void ReadGrid(std::string filename);
        bool GridFile();
    private:
        bool gridFile;
        Grid2D CxFGrid;
        double Polint(std::vector<double> _x, std::vector<double> _y, int n, double x);
};

#endif
