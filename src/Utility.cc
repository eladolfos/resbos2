#include "Utility.hh"

#include <iomanip>
#include <mutex>

typedef std::function<double(double,double,double&)> Integrator;

namespace Utility {

    Integrate::Integrate(std::function<double(double)> func) {
        f = func;
        Integrators.push_back(Integrator(std::bind(&Integrate::GaussKronrodInt,this,std::placeholders::_1,std::placeholders::_2,std::placeholders::_3)));
        Integrators.push_back(Integrator(std::bind(&Integrate::NewtonCotesEPInt,this,std::placeholders::_1,std::placeholders::_2,std::placeholders::_3)));
        Integrators.push_back(Integrator(std::bind(&Integrate::NewtonCotesInt,this,std::placeholders::_1,std::placeholders::_2,std::placeholders::_3)));
        Integrators.push_back(Integrator(std::bind(&Integrate::TrapezoidNEInt,this,std::placeholders::_1,std::placeholders::_2,std::placeholders::_3)));
        Integrators.push_back(Integrator(std::bind(&Integrate::DEQuad,this,std::placeholders::_1,std::placeholders::_2,std::placeholders::_3)));
        count = 0;
        scaleFac = 0;
    }

    std::mutex intMutex;

    double Integrate::GetFunctionValue(double x) {
        std::map<double,double>::iterator it = functionGrid.find(x);
        double fx;
        if(it == functionGrid.end()) {
            fx = f(x);
            functionGrid[x] = fx;
        } else {
            fx = it->second;
        }
        return fx*pow(x,scaleFac);
    }

    double Integrate::GetFunctionValue2(double x) {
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

    double Integrate::GetFunctionValue3(double x) {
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

    std::mutex integrateMutex;

    double Integrate::AdaptiveIntegrate(double a, double b, double aerr, double rerr,int mode) {
        double err;
        double integral = Integrators[mode](a, b, err);
        error.resize(maxSubintervals);
        lowerList.resize(maxSubintervals);
        upperList.resize(maxSubintervals);
        integralList.resize(maxSubintervals);

        error[0] = err;
        lowerList[0] = a;
        upperList[0] = b;
        integralList[0] = integral;

        double errorBound = std::max(aerr, rerr*std::abs(integral)); 

        if(err < errorBound) return integral;

        double area = integral;
        double errorSum = err;
        double errorMax = err;

        int maxError = 0;
        int nSubintervals;

        for(nSubintervals = 2; nSubintervals <= maxSubintervals; ++nSubintervals) {
            double lower1 = lowerList[maxError];
            double upper2 = upperList[maxError];

            double upper1 = (lower1+upper2)*0.5;
            double lower2 = upper1;

            double error1, error2;

            double area1 = Integrators[mode](lower1, upper1, error1);
            double area2 = Integrators[mode](lower2, upper2, error2);

            double area12 = area1+area2;
            double error12 = error1 +error2;
            errorSum += error12 - errorMax;
            area += area12 - integralList[maxError];

            integralList[maxError] = area1;
            integralList[nSubintervals-1] = area2;

            if(error2 > error1) {
                lowerList[nSubintervals-1] = lower1;
                lowerList[maxError] = lower2;
                upperList[nSubintervals-1] = upper1;
                integralList[maxError] = area2;
                integralList[nSubintervals-1] = area1;
                error[maxError] = error2;
                error[nSubintervals-1] = error1;
            } else {
                lowerList[nSubintervals-1] = lower2;
                upperList[maxError] = upper1;
                upperList[nSubintervals-1] = upper2;
                error[maxError] = error1;
                error[nSubintervals-1] = error2;
            }

            maxError = std::distance(error.begin(), std::max_element(error.begin(),error.end())); 

            errorBound = std::max(aerr, rerr*std::abs(area));

            if(errorSum <= errorBound) break;
        }

        integral = 0;

        for(int k = 0; k < nSubintervals; ++k) {
            integral += integralList[k];
        }

        return integral;
    }



    /*
       Newton Cotes integration (3 point rule with end points)
       */

    double Integrate::NewtonCotesEPInt(double a, double b, double &err) {
        double halfLength = (b-a)*0.5;
        double center = (a+b)*0.5;
        //double fCenter = GetFunctionValue(center);

        double resultNC3point = GetFunctionValue(a) + 4*GetFunctionValue(center) + GetFunctionValue(b) ;
        resultNC3point *= (b-a)/6 ;
        double resultNC5point = GetFunctionValue(a) + 4*GetFunctionValue(a/2+center/2) + 2*GetFunctionValue(center) + 4*GetFunctionValue(center/2+b/2) + GetFunctionValue(b) ;    
        resultNC5point *= (b-a)/12 ;

        err = (resultNC5point - resultNC3point)/15 ;

        return resultNC5point ;
    }

    /*
       Newton COtes integration (2 point rule without end points)
       */

    double Integrate::TrapezoidNEInt(double a, double b, double &err) {
        double step = (b-a)/3 ;

        double resultTrap2point = (b-a)/2 * ( GetFunctionValue(a+step) + GetFunctionValue(a+2*step) ) ; 
        double resultTrap4point = (b-a)/4 * ( GetFunctionValue(a+step/2) + GetFunctionValue(a+step) + GetFunctionValue(a+2*step) + GetFunctionValue(b-step/2) ) ;

        err = ( resultTrap4point - resultTrap2point )/3 ;

        return resultTrap4point ;

    }

    /*
       Newton Cotes 4 point rule without end points
       */

    double Integrate::NewtonCotesInt(double a, double b, double &err) {
        double step = (b-a)/5 ;

        double resultNC4point = (b-a)/24 * ( 11*GetFunctionValue(a+step) + GetFunctionValue(a+2*step) + GetFunctionValue(a+3*step) + 11*GetFunctionValue(a+4*step) ) ;
        double resultNC8point = (b-a)/48 * ( 11*GetFunctionValue(a+step/2) + GetFunctionValue(a+step) + GetFunctionValue(a+3*step/2) + 11*GetFunctionValue(a+2*step) + 11*GetFunctionValue(a+3*step) + GetFunctionValue(a+7*step/2) + GetFunctionValue(a+4*step) + 11*GetFunctionValue(b-step/2) ) ;


        err = ( resultNC8point - resultNC4point )/15 ;

        return resultNC8point ;

    }


    // Double exponential transform quadurature
    double Integrate::DEQuad(double a, double b, double &err) {
        double h, ss, z, exz, hcos, hsin, s, dxdz, x1, x2, w;
        const int n = 1000;
        h = 1.0/n;
        ss = 0.5*GetFunctionValue((a+b)/2.0);
        for(int k = -n; k < 0; ++k) {
            z = h*k;
            exz = exp(z);
            hcos = exz+1.0/exz;
            hsin = exz-1.0/exz;
            s = exp(M_PI_4*hsin);
            w = s + 1.0/s;
            dxdz = hcos/(w*w);
            x1 = (b*s+a/s)/w;
            x2 = (a*s+b/s)/w;
            //        std::cout << std::setprecision(16) << x1 << "\t" << x2 << "\t" << a << "\t" << b << "\t" << z << "\t" << GetFunctionValue(x1) << "\t" << GetFunctionValue(x2) << "\t" << dxdz << std::endl;
            if(x1 != a && x1 != b) ss += GetFunctionValue(x1)*dxdz;
            if(x2 != a && x2 != b) ss += GetFunctionValue(x2)*dxdz;
        }

        return 2.0*(b-a)*M_PI_4*h*ss;

    }



    double Integrate::GaussKronrodInt(double a, double b, double &err) {
        double halfLength = (b-a)*0.5;
        double center = (a+b)*0.5;
        double fCenter = GetFunctionValue(center);

        double resultGauss = GaussWgts[GaussWgts.size()-1]*fCenter;
        double resultKronrod = KonrodWgts[KonrodWgts.size()-1]*fCenter;

        for(int j = 1; j < KonrodWgts.size()-GaussWgts.size(); ++j) {
            int jj = 2*j-1;
            double abscissa = halfLength * absc[jj];

            double f1 = GetFunctionValue(center - abscissa);
            double f2 = GetFunctionValue(center + abscissa);
            double fSum = f1+f2;

            resultGauss += GaussWgts[j-1]*fSum;
            resultKronrod += KonrodWgts[jj]*fSum;
        }

        for(int j = 0; j < GaussWgts.size(); j++) {
            int jj = 2*j;
            double abscissa = halfLength * absc[jj];

            double f1 = GetFunctionValue(center - abscissa);
            double f2 = GetFunctionValue(center + abscissa);
            double fSum = f1+f2;

            resultKronrod += KonrodWgts[jj]*fSum;
        }

        double resultMeanKronrod = resultKronrod * 0.5;
        double absDiffIntegral = KonrodWgts[KonrodWgts.size()-1]*(std::abs(fCenter - resultMeanKronrod));
        for(int j = 0; j < KonrodWgts.size()-2; ++j) {
            double abscissa = halfLength * absc[j];
            absDiffIntegral += std::abs(GetFunctionValue(center-abscissa)-resultMeanKronrod)*KonrodWgts[j];
            absDiffIntegral += std::abs(GetFunctionValue(center+abscissa)-resultMeanKronrod)*KonrodWgts[j];
        }

        absDiffIntegral *= halfLength;

        err = absDiffIntegral*
            std::min(1.0,pow(200*std::abs(resultKronrod-resultGauss)*halfLength/absDiffIntegral,1.5));
        if(err != err) {
            return 0;
        }
        //    err = pow(200*std::abs((resultKronrod-resultGauss)*halfLength/absDiffIntegral),1.5);
        //    std::cout << "Error: " << pow(200*std::abs((resultKronrod-resultGauss)*halfLength/absDiffIntegral),1.5) << std::endl;
        return resultKronrod*halfLength;
    }

    void Integrate::ScaleFunc(int n) {
        scaleFac = n;
    }

    double Integrate::Adzint(const double a, const double b, const double aerr, const double rerr, const int iactaIn, const int iactbIn){
        res = 0;
        ers = 0;
        iacta = iactaIn;
        iactb = iactbIn;
        double smll = 1E-20, sml = 1E-12;
        double tmp, target;
        int numold;
        double  errest;
        double ddx = b - a;

        result.resize(maxint);
        err.resize(maxint); 
        u.resize(maxint);
        v.resize(maxint);
        fu.resize(maxint);
        fv.resize(maxint);
        fw.resize(maxint);

        result.clear();
        err.clear(); 
        u.clear();
        v.clear();
        fu.clear();
        fv.clear();
        fw.clear();

        fa = 0; fb = 0; ib = 0; ier = 0;

        if(ddx==0) {
            return 0;
        }
        if(ddx<0) {
            throw std::runtime_error("Integration method only works for b < a");
        }

        if(ddx <= sml) {
            return GetFunctionValue(a+ddx/2.0)*ddx;
        }

        numint = 3;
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
                v[i]=b;
                if(iactb == 0) {
                    fv[i]=GetFunctionValue(b);
                } else {
                    ib = i;
                    fb=GetFunctionValue(b-dx/2.0);
                }
            } else {
                v[i] = a+dx*(i+1);
                fv[i] = GetFunctionValue(v[i]);
            }
            Privcal(i,result[i],err[i]);
        }

        for(int i = 0; i < numint; i++){
            res += result[i];
            ers += err[i];
        }


        double const fac0 = 2.0, facMax=fac0*maxint;
        bool numltmax = true;
        while(ier==0 && ers>target && numltmax) {
            numold = numint;
            double facnum = sqrt((double)numold*fac0);
            do {
                for(int i = 0; i < numold; i++) 
                    if(err[i]*facnum > target) Privspl(i);
                if(facnum > facMax) {numltmax=false;break;}
            }while(numold==numint && (facnum*=fac0));
            target = std::abs(aerr) + std::abs(rerr*res);
        }

        //    if(ier == 1) {
        //        std::clog << "WARNING: maxint reached (target, error): " << target << ", " << ers << std::endl;
        //    }

        errest = ers;
        return res;
    }

    double Integrate::Adzint2(const double a, const double b, const double aerr, const double rerr, const int iactaIn, const int iactbIn){
        res = 0;
        ers = 0;
        iacta = iactaIn;
        iactb = iactbIn;
        double smll = 1E-20, sml = 1E-12;
        double tmp, target;
        int numold;
        double  errest;
        double ddx = b - a;

        result.resize(maxint);
        err.resize(maxint); 
        u.resize(maxint);
        v.resize(maxint);
        fu.resize(maxint);
        fv.resize(maxint);
        fw.resize(maxint);

        result.clear();
        err.clear(); 
        u.clear();
        v.clear();
        fu.clear();
        fv.clear();
        fw.clear();

        fa = 0; fb = 0; ib = 0; ier = 0;

        if(ddx<0) {
            throw std::runtime_error("Integration method only works for b < a");
        }
        if(ddx==0) {
            return 0;
        }

        if(ddx <= sml) {
            return GetFunctionValue2(a+ddx/2.0)*ddx;
        }

        numint = 3;
        double dx = ddx / (double)numint;

        for(int i = 0; i < numint; i++) {
            if(i==0) {
                u[0] = a;
                if(iacta == 0) {
                    fu[0] = GetFunctionValue2(a);
                } else {
                    fa = GetFunctionValue2(a+dx/2.0);
                }
            } else {
                u[i] = v[i-1];
                fu[i] = fv[i-1];
            }
            if(i == numint-1) {
                v[i]=b;
                if(iactb == 0) {
                    fv[i]=GetFunctionValue2(b);
                } else {
                    ib = i;
                    fb=GetFunctionValue2(b-dx/2.0);
                }
            } else {
                v[i] = a+dx*(i+1);
                fv[i] = GetFunctionValue2(v[i]);
            }
            Privcal2(i,result[i],err[i]);
        }

        for(int i = 0; i < numint; i++){
            res += result[i];
            ers += err[i];
        }


        double const fac0 = 2.0, facMax=fac0*maxint;
        bool numltmax = true;
        while(ier==0 && ers>target && numltmax) {
            numold = numint;
            double facnum = sqrt((double)numold*fac0);
            do {
                for(int i = 0; i < numold; i++) 
                    if(err[i]*facnum > target) Privspl2(i);
                if(facnum > facMax) {numltmax=false;break;}
            }while(numold==numint && (facnum*=fac0));
            target = std::abs(aerr) + std::abs(rerr*res);
        }

        if(ier == 1) {
            std::clog << "WARNING: maxint reached (target, error): " << target << ", " << ers << std::endl;
        }

        errest = ers;
        return res;
    }

    double Integrate::Adzint3(const double a, const double b, const double aerr, const double rerr, const int iactaIn, const int iactbIn){
        res = 0;
        ers = 0;
        iacta = iactaIn;
        iactb = iactbIn;
        double smll = 1E-20, sml = 1E-12;
        double tmp, target;
        int numold;
        double  errest;
        double ddx = b - a;

        result.resize(maxintC2);
        err.resize(maxintC2); 
        u.resize(maxintC2);
        v.resize(maxintC2);
        fu.resize(maxintC2);
        fv.resize(maxintC2);
        fw.resize(maxintC2);

        result.clear();
        err.clear(); 
        u.clear();
        v.clear();
        fu.clear();
        fv.clear();
        fw.clear();

        fa = 0; fb = 0; ib = 0; ier = 0;

        if(ddx==0) {
            return 0;
        }
        if(ddx<0) {
            throw std::runtime_error("Integration method only works for b < a");
        }

        if(ddx <= sml) {
            return GetFunctionValue3(a+ddx/2.0)*ddx;
        }

        numint = 3;
        double dx = ddx / (double)numint;

        for(int i = 0; i < numint; i++) {
            if(i==0) {
                u[0] = a;
                if(iacta == 0) {
                    fu[0] = GetFunctionValue3(a);
                } else {
                    fa = GetFunctionValue3(a+dx/2.0);
                }
            } else {
                u[i] = v[i-1];
                fu[i] = fv[i-1];
            }
            if(i == numint-1) {
                v[i]=b;
                if(iactb == 0) {
                    fv[i]=GetFunctionValue3(b);
                } else {
                    ib = i;
                    fb=GetFunctionValue3(b-dx/2.0);
                }
            } else {
                v[i] = a+dx*(i+1);
                fv[i] = GetFunctionValue3(v[i]);
            }
            Privcal3(i,result[i],err[i]);
        }

        for(int i = 0; i < numint; i++){
            res += result[i];
            ers += err[i];
        }


        double const fac0 = 2.0, facMax=fac0*maxint;
        bool numltmax = true;
        while(ier==0 && ers>target && numltmax) {
            numold = numint;
            double facnum = sqrt((double)numold*fac0);
            do {
                for(int i = 0; i < numold; i++) 
                    if(err[i]*facnum > target) Privspl3(i);
                if(facnum > facMax) {numltmax=false;break;}
            }while(numold==numint && (facnum*=fac0));
            target = std::abs(aerr) + std::abs(rerr*res);
        }

        if(ier == 1) {
            std::clog << "WARNING: maxint reached (target, error): " << target << ", " << ers << std::endl;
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

    void Integrate::Privcal(int i, double &result, double &err) {
        double tem, dx, w, er;

        dx = v[i] - u[i];
        w = (u[i] + v[i]) / 2.0;

        if(i == 0 && iacta > 0) {
            fw[i] = fa;
            fa = GetFunctionValue(u[i] + dx/4.0);
            sglint(iacta, fa, fw[i], fv[i], dx, &tem, &er);
        } else if(i == ib && iactb > 0) {
            fw[i] = fb;
            fb = GetFunctionValue(v[i] - dx/4.0);
            sglint(iactb, fb, fw[i], fu[i], dx, &tem, &er);
        } else {
            fw[i] = GetFunctionValue(w);
            tem = dx*(fu[i] + 4.0 * fw[i] + fv[i])/6.0;
            er = dx*(fu[i] - 2.0*fw[i]+fv[i])/12.0;
        }
        result = tem;
        err = std::abs(er);
    }

    void Integrate::Privcal2(int i, double &result, double &err) {
        double tem, dx, w, er;

        dx = v[i] - u[i];
        w = (u[i] + v[i]) / 2.0;

        if(i == 0 && iacta > 0) {
            fw[i] = fa;
            fa = GetFunctionValue2(u[i] + dx/4.0);
            sglint(iacta, fa, fw[i], fv[i], dx, &tem, &er);
        } else if(i == ib && iactb > 0) {
            fw[i] = fb;
            fb = GetFunctionValue2(v[i] - dx/4.0);
            sglint(iactb, fb, fw[i], fu[i], dx, &tem, &er);
        } else {
            fw[i] = GetFunctionValue2(w);
            tem = dx*(fu[i] + 4.0 * fw[i] + fv[i])/6.0;
            er = dx*(fu[i] - 2.0*fw[i]+fv[i])/12.0;
        }

        result = tem;
        err = std::abs(er);
    }

    void Integrate::Privcal3(int i, double &result, double &err) {
        double tem, dx, w, er;

        dx = v[i] - u[i];
        w = (u[i] + v[i]) / 2.0;

        if(i == 0 && iacta > 0) {
            fw[i] = fa;
            fa = GetFunctionValue3(u[i] + dx/4.0);
            sglint(iacta, fa, fw[i], fv[i], dx, &tem, &er);
        } else if(i == ib && iactb > 0) {
            fw[i] = fb;
            fb = GetFunctionValue3(v[i] - dx/4.0);
            sglint(iactb, fb, fw[i], fu[i], dx, &tem, &er);
        } else {
            fw[i] = GetFunctionValue3(w);
            tem = dx*(fu[i] + 4.0 * fw[i] + fv[i])/6.0;
            er = dx*(fu[i] - 2.0*fw[i]+fv[i])/12.0;
        }

        result = tem;
        err = std::abs(er);
    }

    void Integrate::Privspl(int i) {
        double tiny = 1E-20, oldres, olderr, delres, gooderr, sumerr, fac;

        if(numint >= maxint){
            ier = 1;
            return;
        }

        if(i==ib) ib=numint;
        u[numint]=(u[i]+v[i])/2.0;
        v[numint]=v[i];

        fu[numint]=fw[i];
        fv[numint]=fv[i];

        v[i] = u[numint];
        fv[i] = fu[numint];

        oldres = result[i];
        olderr = err[i];

        Privcal(i,result[i],err[i]);
        Privcal(numint,result[numint],err[numint]);

        delres = result[i] + result[numint] - oldres;
        res += delres;

        gooderr = std::abs(delres);

        ers += gooderr - olderr;
        sumerr = err[i] + err[numint];
        if(sumerr > tiny) fac = gooderr / sumerr;
        else fac = 1.0;

        err[i] *= fac;
        err[numint] *= fac;

        numint++;
    }

    void Integrate::Privspl2(int i) {
        double tiny = 1E-20, oldres, olderr, delres, gooderr, sumerr, fac;

        if(numint >= maxint){
            ier = 1;
            return;
        }

        if(i==ib) ib=numint;
        u[numint]=(u[i]+v[i])/2.0;
        v[numint]=v[i];

        fu[numint]=fw[i];
        fv[numint]=fv[i];

        v[i] = u[numint];
        fv[i] = fu[numint];

        oldres = result[i];
        olderr = err[i];

        Privcal2(i,result[i],err[i]);
        Privcal2(numint,result[numint],err[numint]);

        delres = result[i] + result[numint] - oldres;
        res += delres;

        gooderr = std::abs(delres);

        ers += gooderr - olderr;
        sumerr = err[i] + err[numint];
        if(sumerr > tiny) fac = gooderr / sumerr;
        else fac = 1.0;

        err[i] *= fac;
        err[numint] *= fac;

        numint++;
    }

    void Integrate::Privspl3(int i) {
        double tiny = 1E-20, oldres, olderr, delres, gooderr, sumerr, fac;

        if(numint >= maxint){
            ier = 1;
            return;
        }

        if(i==ib) ib=numint;
        u[numint]=(u[i]+v[i])/2.0;
        v[numint]=v[i];

        fu[numint]=fw[i];
        fv[numint]=fv[i];

        v[i] = u[numint];
        fv[i] = fu[numint];

        oldres = result[i];
        olderr = err[i];

        Privcal3(i,result[i],err[i]);
        Privcal3(numint,result[numint],err[numint]);

        delres = result[i] + result[numint] - oldres;
        res += delres;

        gooderr = std::abs(delres);

        ers += gooderr - olderr;
        sumerr = err[i] + err[numint];
        if(sumerr > tiny) fac = gooderr / sumerr;
        else fac = 1.0;

        err[i] *= fac;
        err[numint] *= fac;

        numint++;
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

    double zeta(int n) {
        const double precision = 1E-16;
        double output = 0.0;
        double result = 1.0;

        for(int denom = 2; std::abs(output-result) > precision; ++denom) {
            output += result;
            result = 1.0/pow(denom,n);
        }

        return output;
    }

    double xLi(int n, double x){
        int i = 0, NCUT=27;
        double L=0.0, r=1.0, xt, xln1m;
        double c1[7] = {0.75, -0.58333333333333333, 0.45486111111111111111,
                       -0.3680555555555555555555, 0.3073611111111111111111,
                       -0.2630555555555555555, 0.2294880243764172};
        double c2[7] = {-0.5,0.5,-0.458333333333333333,0.4166666666666666666,
                        -0.3805555555555555555555555,0.35,-0.3241071428571428};
        double zeta3 = 1.2020569031595942854;
        double pi2by6 = M_PI*M_PI/6.0;

        if(x == 1) {
            if(n==3) return zeta3;
            return zeta(n);
        } else if(x==-1) {
            return -(1-pow(2,1-n))*zeta(n);
        }

        if(std::abs(x) - 1 > 1E-16) {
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
                return L;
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

    double Polint(std::vector<double> x_, std::vector<double> y_, int n, double x) {
        // Function to preform a polynomial interpolation of order n
        int ns=0;
        double diff, dift, dif;
        diff = fabs(x-x_[0]);
        std::vector<double> c(n), d(n);
        for(int i = 0; i < n; i++) {
            if((dift=fabs(x-x_[i])) < dif) {
                ns=i;
                dif=dift;
            }
            c[i] = y_[i];
            d[i] = y_[i];
        }
        double y = y_[ns--];
        double ho,hp,w,den;
        for(int m = 1; m < n; m++) {
            for(int i = 0; i <= n-m-1; i++) {
                ho = x_[i]-x;
                hp = x_[i+m]-x;
                w = c[i+1]-d[i];
                if((den=ho-hp) == 0) throw std::runtime_error("Polint: Error in interpolation routine");
                den = w/den;
                d[i] = hp*den;
                c[i] = ho*den;
            }
            y += (2*ns < (n-m) ? c[ns+1] : d[ns--]);
        }
        return y;
    }

    double LambertW(const double z) {
        // Function from Keith Briggs (keithbriggs.info/software/LambertW1.c)

        const double eps = 4E-8, em1 = 0.3678794411714423215955237701614608;
        double p=1.0,e,t,w,l1,l2;
        if(z < -em1 || z >= 0.0) throw std::runtime_error("LambertW: Invalid z argument");
        // Initial approximation 
        if(z<1E-6) { //Series about -1/e
            p=-sqrt(2.0*(2.7182818284590452353602874713526625*z+1.0));
            w=-1.0+p*(1.0+p*(-0.333333333333333333333+p*0.1527777777777777777777));
        } else { // Series about 0
            l1 = log(-z);
            l2 = log(-l1);
            w = l1 - l2 + l2/l1;
        }
        if(std::fabs(p)<1E-4) return w;
        for(int i = 0; i < 10; i++) { //Halley iteration
            e=exp(w);
            t=w*e-z;
            p=w+1.0;
            t/=e*p-0.5*(p+1.0)*t/p;
            w-=t;
            if(std::fabs(t)<eps*(1.0+std::fabs(w))) return w; // relative - absolute error
        }
        std::cout << std::scientific;
        std::cout << "LambertW: Warning: Did not reach desired precision: " << z << "  " << w << "  " << std::fabs(t) << "  " << eps*(1.0+std::fabs(w)) << std::endl;
        std::cout << std::fixed;
        return w;
    }

    void PrintProgBar(int percent) {
        static std::string bar;
        static double percentOld;
        for(int i = 0; i < 50; i++) {
            if(i < percentOld/2) continue;
            else if(i < percent/2) bar.replace(i,1,"=");
            else if(i == percent/2) bar.replace(i,1,">");
            else bar.replace(i,1," ");
        }
        percentOld = percent;

        std::cout << "\r [" << bar << "] ";
        std::cout.width(3);
        std::cout << percent << "%    " << std::flush;
    }

}
