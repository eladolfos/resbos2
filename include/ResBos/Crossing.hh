#ifndef CROSSING_HH
#define CROSSING_HH

#include <vector>
#include <map>
#include <cmath>

#include "ResBos/WmA.hh"

// Class to hold the needed information for preforming the Brent algorithm
class Brent {
    public:
        Brent(std::function<double(double)> func_, double Q_, double y_, double tol_=1E-6) 
            : func(func_), tol(tol_), Q(Q_), y(y_) {};
        double CalcRoot(double a, double b);
    private:
        inline void swap(double &fa, double &fb, double &a, double &b) {
            if(std::abs(fa) < std::abs(fb)) {
                double tmp = a;
                a = b;
                b = tmp;
                tmp = fa;
                fa = fb;
                fb = tmp;
            }
            return;
        };
        std::function<double(double)> func;
        double tol;
        bool mflag;
        double Q, y;
};

#endif
