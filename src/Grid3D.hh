#ifndef GRID3D_HH
#define GRID3D_HH

#include <vector>
#include <algorithm>

class Grid3D {
    public:
        Grid3D(unsigned int xSize, unsigned int ySize, unsigned int zSize) :
            xSize{xSize}, ySize{ySize}, zSize{zSize} {
            grid.reserve(xSize*ySize*zSize);
            x_.reserve(xSize);
            y_.reserve(ySize);
            z_.reserve(zSize);
        };

        void InitGrid(std::vector<double> x_, std::vector<double> y_, std::vector<double> z_);
        void AddPoint(unsigned int i, unsigned int j, unsigned int k, double value);
        void AddPoint(double x, double y, double z, double value);

        // Getters 
        std::vector<double> GetXAxis() {return x_;};
        std::vector<double> GetYAxis() {return y_;};
        std::vector<double> GetZAxis() {return z_;};

        // Find... Finds the nearest point to the value input
        std::vector<double>::const_iterator FindX(double x) const; 
        std::vector<double>::const_iterator FindY(double y) const; 
        std::vector<double>::const_iterator FindZ(double z) const; 
        double FindPoint(unsigned int i, unsigned int j, unsigned int k) const;
        double FindPoint(double x, double y, double z) const;
        unsigned int FindPointLocation(double x, double y, double z) const;

        // Preforms a 3D interpolation of the grid to find the result at the desired input point
        double Interpolate(double x, double y, double z, int xOrder=4, int yOrder=4, int zOrder=4) const;
        double Polint(std::vector<double> x_, std::vector<double> y_, int n, double x) const;
    private:
        std::vector<double> grid, x_, y_, z_;
        unsigned int xSize, ySize, zSize;
};


#endif
