#include "ResBos/Grid1D.hh"
#include "ResBos/Utility.hh"

#include "ResBos/loguru.hpp"

template class std::vector<double>;

namespace Utility {

    void Grid1D::AddPoint(unsigned int i, double value) {
        grid[i] = value; 
    }

    void Grid1D::AddPoint(double x, double value) {
        unsigned int point = FindPointLocation(x);
        grid[point] = value;
    }

    std::vector<double>::const_iterator Grid1D::FindX(double x) const {
        return std::lower_bound(x_.begin(), x_.end(), x);
    }

    double Grid1D::FindPoint(unsigned int i) const {
        return grid[i];
    }

    double Grid1D::FindPoint(double x) const {
        return grid[FindPointLocation(x)];
    }

    unsigned int Grid1D::FindPointLocation(double x, double y) const {
        return std::distance(x_.begin(),FindX(x));
    }


    double Grid1D::Interpolate(double x, int xOrder){
        // Obtain a vector of the nearest xOrder points and ensure it doesn't go over a boundary
        // 1) Check if it is within xOrder/2 of an edge (if the order is odd, add additional point to the end)
        // 2) Fill with the surrounding xOrder elements
        std::vector<double>::iterator itX = std::lower_bound(x_.begin(), x_.end(), x);
        while(std::distance(x_.begin(),itX) < xOrder/2) itX++;
        while(std::distance(itX,x_.end()) < xOrder/2+xOrder%2) itX--;
        std::vector<double> xInterp(itX-xOrder/2,itX+xOrder/2+xOrder%2); 

        std::vector<double> tmp(xOrder);

        for(int i = 0; i < xOrder; i++) {
                tmp[j] = grid[FindPointLocation(xInterp[i])];
        }
        double result = Polint(xInterp,tmp,xOrder,x);
        DLOG_F(3,"Interpolation result: x = %f y = %f f(x,y) = %f",x,y,result);
        return result;
    }

    void Grid1D::PrintGrid() {
        for(unsigned int i = 0; i < xSize; i++) {
            std::cout << x_[i] << "\t" << << grid[i] << std::endl;
        }
    }

}

