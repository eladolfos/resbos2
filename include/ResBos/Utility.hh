#ifndef UTILITY_H
#define UTILITY_H

#include <iostream>
#include <cmath>
#include <functional>
#include <map>
#include <vector>
#include <array>
#include <algorithm>
#include <iterator>

#define minLevel 10
#define maxLevel 100

namespace Utility {

    class Integrate {
        public:
            Integrate();
            Integrate(std::function<double(double)>);
            double Integral(double a, double b, double t);
            void SetFunction(std::function<double(double)>);
            double AdaptiveIntegrate(double a, double b, double aerr, double rerr,int mode);
            double GaussKronrodInt(double a, double b, double &err);
            double NewtonCotesEPInt(double a, double b, double &err);
            double TrapezoidNEInt(double a, double b, double &err);
            double NewtonCotesInt(double a, double b, double &err);
            double DEQuad(double a, double b, double &err);
            double Adzint(const double a, const double b, const double aerr, const double rerr, int iacta, int iactb);
            double Adzint2(const double a, const double b, const double aerr, const double rerr, int iacta, int iactb);
            double Adzint3(const double a, const double b, const double aerr, const double rerr, int iacta, int iactb);
            void ScaleFunc(int n);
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
            static const int maxint = 5000;
            static const int maxintC2 = 1000;
            std::array<double,maxint> err, u, v, result, fu, fv, fw;
            double fa, fb;
            int ib, iacta, iactb, ier, scaleFac;
            int numint;
            double res, ers;

            // Variables to determine which adaptive routine to use
            std::vector<std::function<double(double,double,double&)>> Integrators;

            // Variables for Gauss-Kronrod Integration
            const int n = 7, maxSubintervals = 100;
            const std::vector<double> KonrodWgts = {0.022935322010529,0.063092092629979,0.104790010322250,0.140653259715525,0.169004726639267,0.190350578064785,0.204432940075298,0.209482141084728};
            const std::vector<double> GaussWgts = {0.129484966168870,0.279705391489277,0.381830050505119,0.417959183673469};
            const std::vector<double> absc = {0.991455371120813,0.949107912342759,0.864864423359769,0.741531185599394,0.586087235467691,0.405845151377397,0.207784955007898};
            std::vector<double> error,lowerList,upperList,integralList;
    };

    inline double BesJ0(double x){return j0(x);};
    inline double BesJ1(double x){return j1(x);};
    double DivDif(double* f, double* a, int n, double x, int m); 
    double xLi(int n, double x);
    double Polint(std::vector<double> x_, std::vector<double> y_, int n, double x);
    double LambertW(double z);
    void PrintProgBar(int);

}

#endif
