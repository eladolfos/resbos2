#ifndef SUDGRID_HH
#define SUDGRID_HH

#include <vector>
#include <map>
#include <cstdlib>
#include <cmath>
#include <iostream>

typedef std::map<double,std::map<double,std::map<double,double>>> Grid3D;
typedef std::map<double,std::map<double,double>> Grid2D;
typedef std::map<double,double> Grid1D;

class SudGrid {
    public:
        SudGrid(int e) : eventCheck(e), currentEvent(0) {bInterp = false;};
        void inline AddEntry(double Q, double qt, double y, double Sud) {sudGrid[Q][qt][y] = Sud;};
        double GetPoint(double Q, double qt, double y, int qOrder, int qtOrder, int yOrder);
        void CheckAccuracy(double Q, double qt, double y, double SudExact);
        void SetEventCheck(int check) { eventCheck = check;};
        bool Interpolate() {return bInterp;};
        void Event(double Q, double qt, double y, double SudExact); 
    private:
        const double acc = 1E-6;
        bool bInterp;
        int eventCheck, currentEvent;
        Grid3D sudGrid;
        double Polint(std::vector<double> _x, std::vector<double> _y, int n, double x);
};

#endif
