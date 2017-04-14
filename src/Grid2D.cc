#include "Grid2D.hh"

void Grid2D::InitGrid(std::vector<double> x_, std::vector<double> y_) {
    this -> x_=x_;
    this -> y_=y_; 
}

void Grid2D::AddPoint(unsigned int i, unsigned int j, double value) {
    grid[i+xSize*j] = value; 
}

void Grid2D::AddPoint(double x, double y, double value) {
    unsigned int point = FindPointLocation(x,y);
    grid[point] = value;
}

std::vector<double>::const_iterator Grid2D::FindX(double x) const {
    return std::lower_bound(x_.begin(), x_.end(), x);
}

std::vector<double>::const_iterator Grid2D::FindY(double y) const {
    return std::lower_bound(y_.begin(), y_.end(), y);
}

double Grid2D::FindPoint(unsigned int i, unsigned int j) const {
    return grid[i+xSize*j];
}

double Grid2D::FindPoint(double x, double y) const {
    return grid[FindPointLocation(x,y)];
}

unsigned int Grid2D::FindPointLocation(double x, double y) const {
    unsigned int i = std::distance(x_.begin(),FindX(x));
    unsigned int j = std::distance(y_.begin(),FindY(y));

    return i+xSize*j;
}


double Grid2D::Interpolate(double x, double y, int xOrder, int yOrder) const{
    // Find location of point
    unsigned location = FindPointLocation(x,y);

    // Obtain a vector of the nearest xOrder*yOrder*zOrder points and ensure it doesn't go over a boundary
    // Begin with the x direction
    // 1) Check if it is within xOrder/2 of an edge (if the order is odd, add additional point to the end)
    // 2) Fill with the surrounding xOrder elements
    std::vector<double>::const_iterator itX = std::lower_bound(x_.begin(), x_.end(), x);
    while(std::distance(x_.begin(),itX) < xOrder/2) itX++;
    while(std::distance(itX,x_.end()) < xOrder/2+xOrder%2) itX--;
    std::vector<double> xInterp(itX-xOrder/2,itX+xOrder/2+xOrder%2); 

    // Repeat for y direction
    std::vector<double>::const_iterator itY = std::lower_bound(y_.begin(), y_.end(), y);
    while(std::distance(y_.begin(),itY) < yOrder/2) itY++;
    while(std::distance(itY,y_.end()) < yOrder/2+yOrder%2) itY--;
    std::vector<double> yInterp(itY-yOrder/2,itY+yOrder/2+yOrder%2); 

    std::vector<double> tmp(yOrder), tmp2(xOrder);

    for(int i = 0; i < xOrder; i++) {
        for(int j = 0; j < yOrder; j++) {
            tmp[j] = grid[FindPointLocation(xInterp[i],yInterp[j])];
        }
        tmp2[i] = Polint(yInterp,tmp,yOrder,y);
    }
    return Polint(xInterp,tmp2,xOrder,x);
}

double Grid2D::Polint(std::vector<double> x_, std::vector<double> y_, int n, double x) const {
    // Function to preform a polynomial interpolation of order n
    int ns=0;
    double diff, dift, dif;
    diff = fabs(x-x_[0]);
    std::vector<double> c(n), d(n);
    for(int i = 0; i < n; i++) {
        if((dift=fabs(x-x_[i])) < dif) {
            ns=i;
            dif=dift;
        }
        c[i] = y_[i];
        d[i] = y_[i];
    }
    double y = y_[ns--];
    double ho,hp,w,den;
    for(int m = 1; m < n; m++) {
        for(int i = 0; i <= n-m-1; i++) {
            ho = x_[i]-x;
            hp = x_[i+m]-x;
            w = c[i+1]-d[i];
            if((den=ho-hp) == 0) throw std::runtime_error("Polint: Error in interpolation routine");
            den = w/den;
            d[i] = hp*den;
            c[i] = ho*den;
        }
        y += (2*ns < (n-m) ? c[ns+1] : d[ns--]);
    }
    return y;
}

