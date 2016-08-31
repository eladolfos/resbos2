#ifndef UTILITY_H
#define UTILITY_H

#include <iostream>
#include <cmath>
#include <functional>
#include <map>
#include <vector>

#define minLevel 10
#define maxLevel 100

class Integrate {
    public:
        Integrate();
        Integrate(std::function<double(double)>);
        double Integral(double a, double b, double t);
        void SetFunction(std::function<double(double)>);
        double GaussQuad(double a, double b, int count);
        double Adzint(const double a, const double b, const double aerr, const double rerr, int iacta, int iactb);
        double Adzint2(const double a, const double b, const double aerr, const double rerr, int iacta, int iactb);
        double Adzint3(const double a, const double b, const double aerr, const double rerr, int iacta, int iactb);
    private:
        void sglint(int iact, double f1, double f2, double f3, double dx, double *fint, double *ester);
        void Privcal(int i, double &result, double &err);
        void Privspl(int i);
        double GetFunctionValue(double x);
        double GetFunctionValue2(double x);
        void Privcal2(int i, double &result, double &err);
        void Privspl2(int i);
        double GetFunctionValue3(double x);
        void Privcal3(int i, double &result, double &err);
        void Privspl3(int i);
        double CoarseIntegrate(double a, double b);
        double FineIntegrate(double a, double b);
        int count;
        std::function<double(double)> f;
        std::map<double, double> functionGrid;
        static const int maxint = 1000;
        static const int maxintC2 = 1000;
        std::vector<double> err, u, v, result, fu, fv, fw;
        double fa, fb;
        int ib, iacta, iactb, ier;
        int numint;
        double res, ers;
};

inline double BesJ0(double x){return j0(x);};
double DivDif(double* f, double* a, int n, double x, int m); 
double xLi(int n, double x);

#endif
