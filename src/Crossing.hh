#ifndef CROSSING_HH
#define CROSSING_HH

#include <vector>
#include <map>
#include <cmath>

#include "Resummation.hh"
#include "Asymptotic.hh"

class Brent {
    public:
        Brent(Calc::Asymptotic asym, Calc::Resummation resum, double Q, double y, double tol=1E-8) : Asym(asym), Resum(resum), tol(tol), Q(Q), y(y) {};
        double CalcRoot(double a, double b);
        inline void SetQ(double Q) {this -> Q = Q;};
        inline void SetRapidity(double y) {this -> y = y;};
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
        Calc::Asymptotic Asym;
        Calc::Resummation Resum;
        std::map<double,double> functionGrid;
        double tol;
        bool mflag;
        double Q, y;
};

#endif
