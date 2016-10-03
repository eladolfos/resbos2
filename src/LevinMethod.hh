#ifndef LEVIN_HH
#define LEVIN_HH

#include <functional>
#include <vector>

#include "TVectorD.h"
#include "TMatrixD.h"
#include "TArrayD.h"

class LevinInt {
    public:
        LevinInt(double a, double b, int n);
        double Integrate(std::function<double(double)> f, double r);
    private:
        double u(double x, int k);
        double uPrime(double x, int k);
        double d, a, b;
        int n, n2;
        TMatrixD mat;
        std::vector<double> point;
};


#endif
