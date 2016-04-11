#include "vegas.h"
#include "error.h"
#include "log.h"
#include <iomanip>
#include <pthread.h>

int Vegas::mds, Vegas::ncall, Vegas::nprn, Vegas::itmx;
double Vegas::alph, Vegas::wgt, Vegas::chi2a, Vegas::avgi, Vegas::rand[NDMX];
int Vegas::ndo, Vegas::nd, Vegas::ng, Vegas::npg, Vegas::kd[NDMX],Vegas::ndim;
double Vegas::dxg, Vegas::dv2g, Vegas::xjac, Vegas::dx[NDMX], Vegas::xu[NDMX], Vegas::xl[NDMX];
double Vegas::ti, Vegas::tsi, Vegas::D[NDMX][NDMX], Vegas::Di[NDMX][NDMX];
double Vegas::fb, Vegas::f2b, Vegas::calls, Vegas::ti2;
double Vegas::x[NDMX], Vegas::xi[NDMX][NDMX], Vegas::f, Vegas::f2;
double Vegas::sd, Vegas::xo, Vegas::xn, Vegas::dt[NDMX], Vegas::rc, Vegas::r[NDMX];
int Vegas::ia[NDMX], Vegas::it, Vegas::ndm, Vegas::xnd, Vegas::kg[NDMX];
double Vegas::si, Vegas::si2, Vegas::schi, Vegas::swgt;
double Vegas::y_alph;

void Vegas::Integrate(Process *p, int init, std::ostream &logger, MGrid *g) {

    std::cout << std::showpoint << std::setprecision(6);

    int k, i, rthread;
    // For Multithreading
    std::vector<pthread_t> threads;

    ndim = p -> getNDim();
    //ndim = 1;

    if(init <= 0) {
        mds = ndo = 1; // mds = 0 is for no stratified sampling
        for(int j = 0; j < ndim; j++) {
            xi[j][0] = 1.0;
            xu[j] = 1.0;
            xl[j] = 0.0;
        }

        if (alph < 0.0001) alph = y_alph;
    }

    if(init <= 1) {
        it = 0;
        si = 0;
        si2 = swgt = schi = 0;
    }

    if(init <= 2) {
        nd = NDMX;
        ng = 1;
        if(mds != 0) {
            ng = (int)pow(ncall/2.0+0.25,1.0/ndim);
            mds = 1;
            if(2*ng - NDMX >= 0) {
                mds = -1;
                npg = ng/NDMX + 1;
                nd = ng/npg;
                ng = npg*nd;
            }
        }
        for(k = 1, i = 0; i < ndim; i++) k*=ng;
        npg = std::max((int)ncall/k,2);
        calls=(double)npg*(double)k;
        dxg=1.0/ng;
        for(dv2g = 1, i =0; i < ndim; i++) dv2g *= dxg;
        dv2g = pow(calls*dv2g,2)/npg/npg/(npg-1.0);
        xnd = nd;
        dxg *= xnd;
        xjac = 1.0/calls;
        for(int j = 0; j < ndim; j++) {
            dx[j] = xu[j] - xl[j];
            xjac *= dx[j];
        }
        if(nd != ndo) {
            for(i = 0; i < std::max(nd,ndo); i++) r[i] = 1.0;
            for(int j = 0; j < ndim; j++) rebin((double)ndo/(double)xnd,j);
            ndo = nd;
        }
        if(nprn >= 0) {
            logger << " Interation, Integral, Accumulated Integral, Chi**2/it" << std::endl;
        }
    }
    for(it = 0; it < itmx; it++) {
        ti = 0.0;
        tsi = ti;
        for(int j = 0; j < ndim; j++) {
            kg[j] = 1;
            for(i = 0; i < nd; i++) {
                D[i][j] = ti;
                Di[i][j] = ti;
            }
        }
        for(;;) {
            fb = f2b = 0.0;
// TESTING OUT MULTITHREADING!!
// Only create a thread for each 10000 calls
//            for(k = 0; k < npg/10000; k++) {
//                pthread_t newThread;
//                rthread = pthread_create(&newThread,NULL,Evaluate,(void *)&td[k]);
//                threads.push_back(newThread);
//            }
//            for(k = 0; k < npg; k++) {
//                pthread_join(threads[k], NULL);
//            }
// ADD BACK IN FOR SERIAL CALCULATION!
            for(k = 0; k < npg; k++) {
                yranda();
                wgt = xjac;
                for(int j = 0; j < ndim; j++) {
                    xn = (kg[j] - rand[j])*dxg + 1.0;
                    ia[j] = std::max(std::min((int)xn, NDMX),1);
                    if(ia[j] > 1) {
                        xo = xi[j][ia[j]-1] - xi[j][ia[j]-2];
                        rc = xi[j][ia[j]-2] + (xn - ia[j])*xo;
                    } else {
                        xo = xi[j][ia[j]-1];
                        rc = (xn - ia[j]) * xo;
                    }
                    x[j] = xl[j] + rc*dx[j];
                    wgt *= xo*xnd;
                }
                f = wgt;
                f *= p->XS(x,wgt,g);
                f2 = f*f;
                fb += f;
                f2b += f2;
                for(int j = 0; j <ndim; j++) {
                    Di[ia[j]-1][j] += f;
                    if(mds>=0) D[ia[j]-1][j] += f2;
                }
            }
            f2b = sqrt(f2b*npg);
            f2b = (f2b - fb)*(f2b + fb);
            if(f2b <= 0.0) f2b = TINY;
            ti += fb;
            tsi += f2b;
            if(mds < 0) {
                for(int j = 0; j < ndim; j++) {
                    D[ia[j]-1][j] += f2b;
                }
            }
            for(k = ndim -1; k >= 0; k--) {
                kg[k] %= ng;
                if(++kg[k] != 1) break;
            }
            if(k < 0) break;
        }
        tsi *= dv2g;
        wgt = 1.0/tsi;
        si += wgt*ti;
        schi += wgt*ti*ti;
        swgt += wgt;
        avgi = si/swgt;
        chi2a = (schi - si*avgi)/(it+0.0001);
        if(chi2a < 0.0) chi2a = 0.0;
        sd = sqrt(1.0/swgt);
        tsi = sqrt(tsi);
        if(nprn >= 0 ) {
            logger << std::setw(3) << it+1 << std::setw(10) << ti << " +/-" << std::setw(9) << tsi << std::setw(10) << avgi;
            logger << " +/-" << std::setw(9) << sd << std::setw(10) << chi2a << std::endl;
        }
        for(int j = 0; j < ndim; j++) {
            xo = D[0][j];
            xn = D[1][j];
            D[0][j] = (xo + xn)/2.0;
            dt[j] = D[0][j];
            for(i = 2; i < nd; i++) {
                rc = xo + xn;
                xo = xn;
                xn = D[i][j];
                D[i-1][j] = (rc + xn)/3.0;
                dt[j] += D[i-1][j];
            }
            D[nd-1][j] = (xn + xo)/2.0;
            dt[j] += D[nd-1][j];
        }
        for(int j = 0; j < ndim; j++) {
            rc = 0;
            for(i = 0; i < nd; i++) {
                if(D[i][j] < TINY) D[i][j] = TINY;
                r[i] = pow((1.0-D[i][j]/dt[j])/(log(dt[j])-log(D[i][j])),alph);
                rc += r[i];
            }
            rebin(rc/xnd,j);
        }
    }
}//End VEGAS

void Vegas::rebin(double ra, int j) {
    int i, k=-1;
    double dr = 0.0, xn = 0.0, xo = 0.0;
    double xin[NDMX];

    for(i = 0; i < nd - 1; i++) {
        while(ra > dr) {
            dr += r[(++k)];
            xo = xn;
        }
        if(k>0) xo = xi[j][k-1];
        xn = xi[j][k];
        dr -= ra;
        xin[i] = xn - (xn - xo)*dr/r[k];
    }
    for(i = 0; i < nd - 1; i++) xi[j][i] = xin[i];
    xi[j][nd-1] = 1.0;
}//End rebin

Vegas::Vegas(const Settings* s) {
   ncall = s -> ncall1;
   mds = 0;
   itmx = s -> itmax1;
   alph = 1.5;
}

void Vegas::Update(const Settings* s) {
    ncall = s -> ncall2;
    itmx = s -> itmax2;
}

