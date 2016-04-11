#include "utility.hh"

Integrate::Integrate(std::function<double(double)> func) {
    f = func;
    count = 0;
}


double Integrate::CoarseIntegrate(double a, double b){
    std::map<double,double>::iterator ita = functionGrid.find(a);
    std::map<double,double>::iterator itb = functionGrid.find(b);
    double fa, fb;
    if(ita == functionGrid.end()) {
        fa = f(a);
        functionGrid[a] = fa;
    } else {
        fa = ita->second;
    }
    if(itb == functionGrid.end()) {
        fb = f(b);
        functionGrid[b] = fb;
    } else {
        fb = itb -> second;
    }
    return 0.5*(b-a)*(fa + fb);
}

double Integrate::FineIntegrate(double a, double b){
    double c = (b+a)/2.0;
    std::map<double,double>::iterator ita = functionGrid.find(a);
    std::map<double,double>::iterator itb = functionGrid.find(b);
    std::map<double,double>::iterator itc = functionGrid.find(c);
    double fa, fb, fc;
    if(ita == functionGrid.end()) {
        fa = f(a);
        functionGrid[a] = fa;
    } else {
        fa = ita->second;
    }
    if(itb == functionGrid.end()) {
        fb = f(b);
        functionGrid[b] = fb;
    } else {
        fb = itb -> second;
    }
    if(itc == functionGrid.end()) {
        fc = f(c);
        functionGrid[c] = fc;
    } else {
        fc = itc -> second;
    }
    return 0.25*(b-a)*(fa+2.0*fc+fb);
}

double Integrate::Integral(double a, double b, double tolerance) {
    double coarse = CoarseIntegrate(a,b);
    double fine = FineIntegrate(a,b);

    if(count >= minLevel && fabs(fine - coarse) <= 3.0 * tolerance) {
        return fine;
    } else if(count >= maxLevel) {
        return fine;
    } else {
        ++count;
        return Integral(a, (b+a)/2.0,tolerance/2.0) + Integral((b+a)/2.0, b, tolerance/2.0);
    }
}

double DivDif(double* f, double* a, int nn, double x, int mm){
    double t[20], d[20];
    int n, m, ix, iy, mid, npts, mPlus;
    int ip, l, iSub, i, j;
    int mMax=20;
    if(nn > 2 || mm > 1) {
        n = nn;
        m = std::min(std::min(mm,mMax),n-1);
        mPlus = m+1;
        ix = 0;
        iy = n+1;
        while(iy-ix>1){
            if(a[0] < a[n]) {
                mid = (ix+iy)/2;
                if(x>=a[mid-1]) {
                    ix=mid;
                } else {
                    iy=mid;
                }
            } else {
                mid = (ix+iy)/2;
                if(x<=a[mid-1]) {
                    ix=mid;
                } else {
                    iy=mid;
                }
            }
        }
        npts=m+2-m%2;
        ip=0;
        l=0;
        while(ip < npts){
            iSub=ix+l;
            if(!(1<=iSub && iSub<= n)){
                npts=mPlus;
            } else {
                ip++;
                t[ip-1]=a[iSub-1];
                d[ip-1]=f[iSub-1];
            }
            l=-l;
            if(l>=0) l++;
        }
        bool extra=npts!=mPlus;

        for(l=1; l<m; l++){
            if(extra) {
                iSub=mPlus-l;
                d[m+1]=(d[m+1]-d[m-1])/(t[m+1]-t[iSub-1]);
            }
            i=mPlus;
            for(int j=l; j < m; j++) {
                iSub = i-l;
                d[i-1]=(d[i-1]-d[i-2])/(t[i-1]-t[iSub-1]);
                i--;
            }
        }

        double tot = d[mPlus-1];
        if(extra) tot = 0.5*(tot+d[m+1]);
        j=m;
        for(l=1;l<m;l++){
            tot=d[j-1]+(x-t[j-1])*tot;
            j--;
        }
        return tot;
    } else return 0;
}

double xLi(int n, double x){
    int i = 0, NCUT=27;
    double L=0.0, r=1.0, xt, xln1m;
    double c1[7] = {0.75, -0.58333333333333333, 0.45486111111111111111, -0.3680555555555555555555, 0.3073611111111111111111, -0.2630555555555555555,0.2294880243764172};
    double c2[7] = {-0.5,0.5,-0.458333333333333333,0.4166666666666666666,-0.3805555555555555555555555,0.35,-0.3241071428571428};
    double zeta3 = 1.20205690315959;
    double pi2by6 = 1.64493406684823;

    if(fabs(x) > r) {
        std::cout << "Li: x out of range (-1,1) , x=" << x << std::endl;
        exit(-1);
    }

    if(n < 0) {
        std::cout << "The polilogartihm Li undefined for n=" << n << std::endl;
        exit(-1);
    } else if (n == 0) {
        return x/(1-x);
    } else if (n == 1) {
        return -log(1-x);
    } else if (n == 2) {
        if (x == 0) {
            return 0;
        } else if (x >= -0.5 && x <= 0.5) {
            while(i  < NCUT){
                i++;
                r*=x;
                L+=r/i/i;
            }
            return L;
        } else if(x>0.5) {
            xt = 1.0-x;
            L = pi2by6 - log(x)*log(xt);
            while(i < NCUT) {
                i++;
                r*=xt;
                L-=r/i/i;
            }
        } else if(x<-0.5) {
            xt=-x/(1-x);
            L=-0.5*log(1-x)*log(1-x);
            while(i < NCUT) {
                i++;
                r*=xt;
                L-=r/i/i;
            }
            return L;
        }
    } else if(n==3 && x >= 0.9) {
        L = zeta3+pi2by6*log(x);
        xt=(1-x);
        xln1m=log(xt);

        for (i = 2; i < 9; i ++) {
            L += (c1[i-2]+c2[i-2]*xln1m)*pow(xt,i);
        }
        return L;
    } else {
        while (i < NCUT) {
            i++;
            r*=x;
            L+=r/pow((double)i,double(n));
        }
        return L;
    }
}
