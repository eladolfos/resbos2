#include "CxFGrid.hh"
#include <future>

std::mutex CxFGridMutex;

double CxFGrid::GetPoint(double x, double b, int xOrder, int bOrder) {
    std::vector<double> _x(xOrder), _b(bOrder), CxF(xOrder), tmp(bOrder);

    Grid2D::iterator lowX = CxFGrid.lower_bound(x);
    if(lowX == CxFGrid.end()) --lowX;
    if(lowX == --CxFGrid.end()) --lowX;
    std::advance(lowX,-xOrder/2-1);

    for(int i = 0; i < xOrder; i++) {
        ++lowX;
        Grid1D::iterator lowB = lowX->second.lower_bound(b);
        if(lowB == lowX->second.end()) --lowB;
        if(lowB == --lowX->second.end()) --lowB;
        std::advance(lowB,-bOrder/2-1);

        for(int j = 0; j < bOrder; j++) {
            ++lowB;
            _b[j] = lowB->first;
            tmp[j] = lowB->second;
        }
        CxF[i] = Polint(_b,tmp,bOrder,b);
        _x[i] = lowX->first;
    }
    return Polint(_x,CxF,xOrder,x);
}

double CxFGrid::Polint(std::vector<double> _x, std::vector<double> _y, int n, double x) {
    int ns=0;
    double diff, dift, dif;
    diff = fabs(x-_x[0]);
    std::vector<double> c(n), d(n);
    for(int i = 0; i < n; i++) {
        if((dift=fabs(x-_x[i])) < dif) {
            ns=i;
            dif=dift;
        }
        c[i] = _y[i];
        d[i] = _y[i];
    }
    double y = _y[ns--];
    double ho,hp,w,den;
    for(int m = 1; m < n; m++) {
        for(int i = 0; i <= n-m-1; i++) {
            ho = _x[i]-x;
            hp = _x[i+m]-x;
            w = c[i+1]-d[i];
            if((den=ho-hp) == 0) throw std::runtime_error("CxFGrid: Error in interpolation routine");
            den = w/den;
            d[i] = hp*den;
            c[i] = ho*den;
        }
        y += (2*ns < (n-m) ? c[ns+1] : d[ns--]);
    }
    return y;
}

void CxFGrid::WriteGrid(std::string filename) {
    std::ofstream out(filename);
    for(auto &x : CxFGrid) {
        for(auto &b : x.second) {
            out << x.first << "\t" << b.first << "\t" << b.second << std::endl; 
        }
    }
}
