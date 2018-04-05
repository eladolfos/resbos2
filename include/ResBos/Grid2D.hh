#ifndef GRID2D_HH
#define GRID2D_HH

#include <vector>
#include <algorithm>

namespace Utility {

    class Grid2D {
        public:
            Grid2D(std::vector<double> x, std::vector<double> y) :
                x_{x}, y_{y} {
                    xSize = x.size(); ySize = y.size();
                    grid.reserve(x.size()*y.size());
                };

            Grid2D(std::vector<double> x, std::vector<double> y, std::vector<double> g) :
                x_(x), y_(y), grid(g) {
                    xSize = x.size(); ySize = y.size();
                };

            void AddPoint(unsigned int i, unsigned int j, double value);
            void AddPoint(double x, double y, double value);

            // Find... Finds the nearest point to the value input
            std::vector<double>::const_iterator FindX(double x) const; 
            std::vector<double>::const_iterator FindY(double y) const; 
            double FindPoint(unsigned int i, unsigned int j) const;
            double FindPoint(double x, double y) const;
            unsigned int FindPointLocation(double x, double y) const;

            //Get returns point at a given grid point
            double GetX(int i) const {return x_[i];}
            double GetY(int i) const {return y_[i];}
            unsigned int GetXDim() const {return x_.size();}
            unsigned int GetYDim() const {return y_.size();}

            // Preforms a 3D interpolation of the grid to find the result at the desired input point
            double Interpolate(double x, double y, int xOrder=5, int yOrder=4);
            //        double Polint(std::vector<double> x_, std::vector<double> y_, int n, double x) const;

            void PrintGrid();
        private:
            std::vector<double> grid, x_, y_;
            unsigned int xSize, ySize;
    };

}


#endif
