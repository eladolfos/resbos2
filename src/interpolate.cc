#include "interpolate.h"
#include "error.h"

#define TINY 1.E-30

double polin3(int l, int m, int n, double x1, double x2, double x3, std::vector<double> y,  std::vector<double> x1_, std::vector<double> x2_, std::vector<double> x3_) {
    std::vector<double> ytmp3(n);
    std::vector<double> ytmp2(m);
    std::vector<double> ytmp1(l);
    double sig;

    for(int i1 = 0; i1 < l; i1++) {
        for(int i2 = 0; i2 < m; i2++) {
            for(int i3 = 0; i3 < n; i3++) {
                ytmp3.at(i3) = y.at(n*i3+i2+m*n*i1);
            }
            ytmp2.at(i2) = polint(n,x3,x3_,ytmp3);
            if(ytmp2.at(i2) < 0 && ytmp3.at(1) > 0 && ytmp3.at(2) > 0) {
                ytmp2.at(i2) = ratint(n,x3,x3_,ytmp3);
            }
        }
        ytmp1.at(i1) = polint(m,x2,x2_,ytmp2);
    }
    sig = polint(l,x1,x1_,ytmp1);

    return sig;

}//End polin3

double polint(int n, double x, const std::vector<double> x_, const std::vector<double> y_) {
    unsigned char i, m, ns = 1;
    double den, dift, ho, hp, w;
    double dif = std::fabs(x - x_[0]);

    double c[n];
    double d[n];

    for (i = 0; i < n; ++i) {
        if ((dift = std::fabs(x - x_[i])) < dif) {
            ns = i;
            dif = dift;
        }
        c[i] = y_[i];
        d[i] = y_[i];
    }

    double y = y_[ns--];

    for (m = 1; m < n-1 ; ++m) {
        for ( i = 0; i < n - m; ++i) {
            ho = x_[i] - x;
            hp = x_[i + m] - x;
            w = c[i + 1] - d[i];
            if(std::abs(den = ho - hp) < TINY) error(" Denominator too small in polint", 99);

            den = w/den;
            d[i] = hp*den;
            c[i] = ho*den;
        }

        y += (2.*ns < (n - m) ? c[ns + 1] : d[ns--] );
    }

    return y;
}// End polint

double ratint(int n, double x, const std::vector<double> x_, const std::vector<double> y_) {
    unsigned int ns = 1, i, m;
    double hh = std::fabs(x - x_[0]), h;
    double w,t,dd;

    double c[n], d[n];

    for (i = 0; i < n; i++) {
        h = std::fabs(x - x_[i]);
        if ( h == 0 ) return y_[i];
        else if ( h < hh ) {
            ns = i;
            hh = h;
        }
        c[i] = y_[i];
        d[i] = y_[i]+TINY;
//        std::cout << c[i] << "\t" << d[i] << std::endl;
    }

    double y = y_[ns--];

    for (m = 1; m < n-1; m++) {
        for (i = 0; i < n - m; i++) {
            w = c[i+1] - d[i];
            h = x_[i+m] - x;
            t = (x_[i] - x)*d[i]/h;
            dd = t - c[i+1];
//            std::cout << w << "\t" << h << "\t" << t << "\t" << c[i+1] << "\t" << d[i] << std::endl;
            if(dd == 0) error(" DD = 0 in ratint", 99);
            dd = w / dd;
            d[i] = c[i+1] * dd;
            c[i] = t * dd;
        }
        
        y += (2.*ns < (n - m) ? c[ns + 1] : d[ns--] );
    }

    return y;
}// End ratint


