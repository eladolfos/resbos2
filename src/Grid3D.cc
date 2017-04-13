#include "Grid3D.hh"

void Grid3D::InitGrid(std::vector<double> x_, std::vector<double> y_, std::vector<double> z_) {
    this -> x_=x_;
    this -> y_=y_; 
    this -> z_=z_;
}

void Grid3D::AddPoint(unsigned int i, unsigned int j, unsigned int k, double value) {
    grid[i+xSize*(j+ySize*k)] = value; 
}

void Grid3D::AddPoint(double x, double y, double z, double value) {
    unsigned int point = FindPointLocation(x,y,z);
    grid[point] = value;
}

std::vector<double>::const_iterator Grid3D::FindX(double x) const {
    return std::lower_bound(x_.begin(), x_.end(), x);
}

std::vector<double>::const_iterator Grid3D::FindY(double y) const {
    return std::lower_bound(y_.begin(), y_.end(), y);
}

std::vector<double>::const_iterator Grid3D::FindZ(double z) const {
    return std::lower_bound(z_.begin(), z_.end(), z);
}

double Grid3D::FindPoint(unsigned int i, unsigned int j, unsigned int k) const {
    return grid[i+xSize*(j+ySize*k)];
}

double Grid3D::FindPoint(double x, double y, double z) const {
    return grid[FindPointLocation(x,y,z)];
}

unsigned int Grid3D::FindPointLocation(double x, double y, double z) const {
    unsigned int i = std::distance(x_.begin(),FindX(x));
    unsigned int j = std::distance(y_.begin(),FindY(y));
    unsigned int k = std::distance(z_.begin(),FindZ(z));

    return i+xSize*(j+ySize*k);
}


double Grid3D::Interpolate(double x, double y, double z, int xOrder, int yOrder, int zOrder) const{
    // Find location of point
    unsigned location = FindPointLocation(x,y,z);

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

    // Repeat for z direction
    std::vector<double>::const_iterator itZ = std::lower_bound(z_.begin(), z_.end(), z);
    while(std::distance(z_.begin(),itZ) < zOrder/2) itZ++;
    while(std::distance(itZ,z_.end()) < zOrder/2+zOrder%2) itZ--;
    std::vector<double> zInterp(itZ-zOrder/2,itZ+zOrder/2+zOrder%2); 

    std::vector<double> tmp(zOrder), tmp2(yOrder), tmp3(xOrder);

    for(int i = 0; i < xOrder; i++) {
        for(int j = 0; j < yOrder; j++) {
            for(int k = 0; k < zOrder; k++) {
                tmp[k] = grid[FindPointLocation(xInterp[i],yInterp[j],zInterp[k])];
            }
            tmp2[j] = Polint(zInterp,tmp,zOrder,z);
        }
        tmp3[i] = Polint(yInterp,tmp2,yOrder,y);
    }
    return Polint(xInterp,tmp3,xOrder,x);
}

double Grid3D::Polint(std::vector<double> x_, std::vector<double> y_, int n, double x) const {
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

