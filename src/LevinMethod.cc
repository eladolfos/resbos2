#include "LevinMethod.hh"
#include "TDecompSVD.h"
#include "Utility.hh"

LevinInt::LevinInt(double a, double b, int n) {
    this -> n = n;
    n2 = 2*n;
    this -> a = a;
    this -> b = b;
    d = (a+b)/2.0+1E-8;
    for(int i = 0; i < n; i++) {
        point.push_back(a+i*(b-a)/(double)(n-1));
    }
    mat.ResizeTo(n2,n2);
    for(int i = 0; i < n; i++) {
        for(int k = 0; k < n; k++) {
            mat(i,k) = uPrime(point[i],k+1);
            mat(i,k+n) = 0;
            mat(i+n,k) = 0;
            mat(i+n,k+n) = uPrime(point[i],k+1)-u(point[i],k+1)/point[i];
        }
    }
}

double LevinInt::u(double x, int k) {
    return pow(x-d,k-1);
}

double LevinInt::uPrime(double x, int k) {
    return (k-1)*pow(x-d,k-2);
}

double LevinInt::Integrate(std::function<double(double)> f, double r) {
    bool good;
    TVectorD rhs(n2), result(n2);
    for(int i = 0; i < n; i++) {
        for(int k = 0; k < n; k++) {
            mat(i,k+n) = r*u(point[i],k+1);
            mat(i+n,k) = -r*u(point[i+n],k+1);
        }
    }

    for(int i = 0; i < 2*n; i++) {
        for(int k = 0; k < 2*n; k++) {
            std::cout << mat(i,k) << " ";
        }
        std::cout << std::endl;
    }

    for(int i = 0; i < n; i++) {
        rhs(i) = f(point[i]);
        rhs(i+n) = 0;
    }

    for(int i = 0; i < 2*n; i++) {
        std::cout << rhs(i) << std::endl;
    }

    TDecompSVD matSVD(mat);
    result = matSVD.Solve(rhs,good);
    if(!good) std::runtime_error("LevinMethod: Failure to find a solution for the Levin Integration Method.");
    double term1 = 0, term2 = 0, term3 = 0, term4 = 0;
    for(int k = 0; k < n; k++) {
        term1 += result(k)*u(b,k+1);
        term2 += result(k)*u(a,k+1);
        term3 += result(n+k)*u(b,k+1);
        term4 += result(n+k)*u(a,k+1);
    }

    return term1*BesJ0(r*b)-term2*BesJ0(r*a)+term3*BesJ1(r*b)-term4*BesJ1(r*a);

}
