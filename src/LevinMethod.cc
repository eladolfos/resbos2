#include "LevinMethod.hh"
#include "TDecompSVD.h"
#include "Utility.hh"

LevinInt::LevinInt(double a, double b, int n) {
    this -> n = n;
    n2 = 2*n;
    this -> a = a;
    this -> b = b;
    d = (a+b)/2.0+1E-9;
    for(int i = 0; i < n; i++) {
        point.push_back(a+i*(b-a)/(double)(n-1));
    }
    mat.ResizeTo(n2,n2);
    for(int i = 0; i < n; i++) {
        for(int k = 0; k < n; k++) {
            mat(i,k) = uPrime(point[i],k);
            mat(i,k+n) = 0;
            mat(i+n,k) = 0;
            mat(i+n,k+n) = uPrime(point[i],k)-u(point[i],k)/point[i];
        }
    }
}

double LevinInt::u(double x, int k) {
    return pow(x-d,k);
}

double LevinInt::uPrime(double x, int k) {
    return k*pow(x-d,k-1);
}

double LevinInt::Integrate(std::function<double(double)> f, double r) {
    bool good;
    TVectorD rhs(n2), result(n2);
    for(int i = 0; i < n; i++) {
        for(int k = 0; k < n; k++) {
            mat(i,k+n) = r*u(point[i],k);
            mat(i+n,k) = -r*u(point[i],k);
        }
    }

    for(int i = 0; i < n; i++) {
        rhs(i) = f(point[i]);
        rhs(i+n) = 0;
    }


    TDecompSVD matSVD(mat);
    result = matSVD.Solve(rhs,good);
    if(!good) std::runtime_error("LevinMethod: Failure to find a solution for the Levin Integration Method.");
    double term1 = 0, term2 = 0, term3 = 0, term4 = 0;
    for(int k = 0; k < n; k++) {
        term1 += result(k)*u(b,k);
        term2 += result(k)*u(a,k);
        term3 += result(n+k)*u(b,k);
        term4 += result(n+k)*u(a,k);
    }

    return term1*BesJ0(r*b)-term2*BesJ0(r*a)+term3*BesJ1(r*b)-term4*BesJ1(r*a);

}
