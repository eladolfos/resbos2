#ifndef VEGAS_H
#define VEGAS_H

#include <stdint.h>
#include <math.h>
#include <algorithm>
#include "process.h"

#define NDMX 50
#define TINY 1.E-30

class Vegas{
    public:
        void Integrate(Process *p,int init, std::ostream &logger, MGrid *g);
        Vegas(const Settings *s);
        void Update(const Settings *s);

    private:
        void rebin(double ra, int j);
        inline void yranda() {
            for(int i = 0; i < ndim; i++) {
                rand[i] = rn();
            }
        }//End yranda
        inline double rn() {
            uint64_t x=seed;
            seed++;
            return (double) next(x)/(pow(2,64)-1);
        }//End rn
        static int mds, ncall, nprn, itmx;
        static double alph, wgt, chi2a, avgi, rand[NDMX];
        static int ndo, nd, ng, npg, kd[NDMX],ndim;
        static double dxg, dv2g, xjac, dx[NDMX], xu[NDMX], xl[NDMX];
        static double ti, tsi, D[NDMX][NDMX], Di[NDMX][NDMX], fb, f2b, calls, ti2;
        static double x[NDMX], xi[NDMX][NDMX], f, f2, sd, xo, xn, dt[NDMX], rc, r[NDMX];
        static int ia[NDMX], it, ndm, xnd, kg[NDMX];
        static double si, si2, schi, swgt;
        static double y_alph;
        uint64_t seed;

};

//void * Evaluate(void * args) {
//}

#endif
