#include "Utility.hh"

Integrate::Integrate(std::function<double(double)> func) {
    f = func;
    count = 0;
}

double Integrate::GetFunctionValue(double x) {
    std::map<double,double>::iterator it = functionGrid.find(x);
    double fx;
    if(it == functionGrid.end()) {
        fx = f(x);
        functionGrid[x] = fx;
    } else {
        fx = it->second;
    }
    return fx;
}

double Integrate::CoarseIntegrate(double a, double b){
    double fa = GetFunctionValue(a), fb = GetFunctionValue(b);
    return 0.5*(b-a)*(fa + fb);
}

double Integrate::FineIntegrate(double a, double b){
    double c = (b+a)/2.0;
    double fa = GetFunctionValue(a), fb = GetFunctionValue(b), fc = GetFunctionValue(c);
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

double Integrate::GaussQuad(double a, double b, int count) {
    double dx = (b-a)/(double)count;
    double dxl = dx*(0.5-sqrt(3.0)/6.0);
    double dxr = dx*(0.5+sqrt(3.0)/6.0);
    double sum;
    for(int i = 0; i < count; i++) {
        double xa = a + i*dx+dxl;
        double xb = a + i*dx+dxr;
        double fa = GetFunctionValue(xa);
        double fb = GetFunctionValue(xb);
        sum += fa+fb;
    }
    return sum*dx/2.0;
}

double Integrate::Adzint(const double a, const double b, const double aerr, const double rerr, const int iacta, const int iactb){
    double smll = 1E-20, sml = 1E-12;
    double tmp, target;
    int numold;
    int ib;
    double res=0, ers=0, errest;
    static const int maxint = 1000;
    std::vector<double> err(maxint), u(maxint), v(maxint), result(maxint), fu(maxint), fv(maxint), fw(maxint);
    double fa, fb;
    double ddx = b - a;
    if(ddx<0) {
        throw std::runtime_error("Integration method only works for b < a");
    }
    if(ddx==0) {
        return 0;
    }

    if(ddx <= sml) {
        return GetFunctionValue(a+ddx/2.0)*ddx;
    }

    int numint = 3;
    double dx = ddx / (double)numint;

    for(int i = 0; i < numint; i++) {
        if(i==0) {
            u[0] = a;
            if(iacta == 0) {
                fu[0] = GetFunctionValue(a);
            } else {
                fa = GetFunctionValue(a+dx/2.0);
            }
        } else {
            u[i] = v[i-1];
            fu[i] = fv[i-1];
        }
        if(i == numint-1) {
            v[numint-1]=b;
            if(iactb == 0) {
                fv[numint-1]=GetFunctionValue(b);
            } else {
                ib = i;
                fb=GetFunctionValue(b-dx/2.0);
            }
        } else {
            v[i] = a+dx*(i+1);
            fv[i] = GetFunctionValue(v[i]);
        }
        double tem, w, er;

        dx = v[i] - u[i];
        w = (u[i] + v[i])/2.0;

        if(i==0 && iacta > 0) {
            fw[i] = fa;
            fa = GetFunctionValue(u[i]+dx/4.0);
            sglint(iacta, fa, fw[i], fv[i], dx, &tem, &er);
        } else if(i==ib && iactb > 0) {
            fw[i] = fb;
            fb = GetFunctionValue(v[i]-dx/4.0);
            sglint(iacta, fb, fw[i], fu[i], dx, &tem, &er);
        } else {
            fw[i] = GetFunctionValue(w);
            tem = dx * (fu[i] + 4.0*fw[i]+fv[i])/6.0;
            er = dx * (fu[i] - 2.0*fw[i] + fv[i])/12.0;
        }

        result[i] = tem;
        err[i] = std::abs(er);
    }

    for(int i = 0; i < numint; i++){
        res += result[i];
        ers += err[i];
    }


    target = std::abs(aerr) + std::abs(rerr*res);
    if(target < 1E-16) target = 1E-16;
    double const fac0 = 2.0, facMax=fac0*maxint;
    bool numltmax = true;
    while(ers>target && numltmax) {
        numold = numint;
        double facnum = sqrt((double)numold*fac0);
        do {
            for(int i = 0; i < numold; i++) 
                if(err[i]*facnum > target) {
                    double tiny = 1E-20, oldres, olderr, delres, goderr, sumerr, fac;
                    if(numint >= maxint) {
                        std::cout << "maxint" << std::endl;
                        return 0;
                    }

                    numint++;
                    if(i == ib) ib = numint-1;
                    u[numint-1]=(u[i]+v[i])/2.0;
                    v[numint-1]=v[i];

                    fu[numint-1] = fw[i];
                    fv[numint-1] = fv[i];

                    v[i] = u[numint-1];
                    fv[i] = fu[numint-1];

                    oldres = result[i];
                    olderr = err[i];

                    double tem, w, er;

                    dx = v[i] - u[i];
                    w = (u[i] + v[i])/2.0;

                    if(i==0 && iacta > 0) {
                        fw[i] = fa;
                        fa = GetFunctionValue(u[i]+dx/4.0);
                        sglint(iacta, fa, fw[i], fv[i], dx, &tem, &er);
                    } else if(i==ib && iactb > 0) {
                        fw[i] = fb;
                        fb = GetFunctionValue(v[i]-dx/4.0);
                        sglint(iacta, fb, fw[i], fu[i], dx, &tem, &er);
                    } else {
                        fw[i] = GetFunctionValue(w);
                        tem = dx * (fu[i] + 4.0*fw[i]+fv[i])/6.0;
                        er = dx * (fu[i] - 2.0*fw[i] + fv[i])/12.0;
                    }

                    result[i] = tem;
                    err[i] = std::abs(er);
                    dx = v[numint-1]-u[numint-1];
                    w = (u[numint-1]+v[numint-1])/2.0;

                    if(numint==2 && iacta > 0){
                        fw[numint-1] = fa;
                        fa = GetFunctionValue(u[numint-1]+dx/4.0);
                        sglint(iacta, fa, fw[numint-1], fv[numint-1], dx, &tem, &er);
                    } else if(numint==ib+1 && iactb > 0) {
                        fw[numint-1] = fb;
                        fb = GetFunctionValue(v[numint-1]-dx/4.0);
                        sglint(iacta, fb, fw[numint-1], fu[numint-1], dx, &tem, &er);
                    } else {
                        fw[numint-1] = GetFunctionValue(w);
                        tem = dx * (fu[numint-1] + 4.0*fw[numint-1]+fv[numint-1])/6.0;
                        er = dx * (fu[numint-1] - 2.0*fw[numint-1] + fv[numint-1])/12.0;
                    }

                    result[numint-1] = tem;
                    err[numint-1] = std::abs(er);

                    delres = result[i] + result[numint-1] - oldres;
                    res += delres;

                    goderr = std::abs(delres);
                    ers += goderr - olderr;
                    sumerr = err[i] + err[numint-1];
                    if(sumerr > tiny) fac = goderr/sumerr;
                    else fac = 1.0;

                    err[i] *= fac;
                    err[numint-1] *= fac;
                }

            if(facnum > facMax) {numltmax=false;break;}
        }while(numold==numint && (facnum*=fac0));
        target = std::abs(aerr) + std::abs(rerr*res);
        if(target < 1E-16) target = 1E-16;
    }
    errest = ers;
    return res;
}

void Integrate::sglint(int iact, double f1, double f2, double f3, double dx, double *fint, double *ester) {
    double tem, tmp, er;
    double huge = 1E20;
    tem = dx * (4.0*f1+3.0*f2+2.0*f3)/9.0;
    er = dx * (4.0*f1 - 6.0*f2 + 2.0*f3) / 9.0;

    if(iact == 2) {
        double t1 = f2 - f1;
        double t2 = f3 - f2;
        if(t1*t2 <= 0) {
            *fint = tem;
            *ester = er;
            return;
        }
        double t3 = t2 - t1;
        double t12=t1*t1;
        if(std::abs(f3)*huge < t12) {
            *fint = tem;
            *ester = er;
            return;
        }
        double cc = log(t2/t1)/log(2.0);
        if(cc <= 1.0) {
            *fint = tem;
            *ester = er;
            return;
        }
        double bb = t12/t3;
        double aa = (f1*f3 - f2*f2)/t3;
        double tmp = dx*(aa+bb*pow(4,cc)/(cc+1));
        er = tem - tmp;
        tem = tmp;
    }

    *fint = tem;
    *ester = er;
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
