#ifndef UTILITY_H
#define UTILITY_H

#include <iostream>
#include <cmath>
#include <functional>
#include <map>

#define minLevel 10
#define maxLevel 100

class Integrate {
    public:
        Integrate();
        Integrate(std::function<double(double)>);
        double Integral(double a, double b, double t);
        void SetFunction(std::function<double(double)>);
        double GaussQuad(double a, double b, int count);
    private:
        double GetFunctionValue(double x);
        double CoarseIntegrate(double a, double b);
        double FineIntegrate(double a, double b);
        int count;
        std::function<double(double)> f;
        std::map<double, double> functionGrid;
};

inline double BesJ0(double x){return j0(x);};
double DivDif(double* f, double* a, int n, double x, int m); 
double xLi(int n, double x);

#endif
