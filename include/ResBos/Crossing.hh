#ifndef CROSSING_HH
#define CROSSING_HH

#include <vector>
#include <map>
#include <cmath>

#include "ResBos/ResBos2.hh"
#include "ResBos/Total.hh"

class Brent {
    public:
        Brent(ResBos::Total* tot, double Q, double y, double tol=1E-3) : tot(tot), tol(tol), Q(Q), y(y) {};
        double CalcRoot(double a, double b);
    private:
        double GetFunctionValue(double a);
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
        ResBos::Total* tot;
        double tol;
        bool mflag;
        double Q, y;
};

#endif
