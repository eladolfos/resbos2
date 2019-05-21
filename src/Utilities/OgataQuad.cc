#include "ResBos/Utility.hh"

#include "ResBos/loguru.hpp"

#include "ResBos/BesselZeros.hh"

namespace Utility {
    const size_t nBesselJ = besselZero.size();

    inline double psi(double const& t) {
        return t*tanh(M_PI*sinh(t)/2);
    }

    inline double psip(double const& t) {
        return (M_PI*t*cosh(t)+sinh(M_PI*sinh(t)))/(1+cosh(M_PI*sinh(t)));
    }

    OgataQuad::OgataQuad() {
        h = 1E-2;
        init();
    }

    void OgataQuad::init() {
        for(auto zero : besselZero) {
            double z = zero/M_PI;
            double x = M_PI*psi(h*z)/h;
            xf.push_back(x);
            weights.push_back(M_PI*y0(zero)*psip(h*z)/j1(zero));
        }

        N = size_t(M_PI/h) < nBesselJ ? size_t(M_PI/h) : nBesselJ;
        LOG_IF_F(WARNING, N == nBesselJ, "OgataQuad: Number of iterations greater than tabled zeros.");
    }

    double OgataQuad::Transform(std::function<double(double const&)> func, double& err, double const& rerr, double const& aerr) const {
        double result = 0;
        size_t i;
        for(i = 0; i < N; ++i) {
            LOG_F(9,"xf[%d] = %e",i,xf[i]);
            err = weights[i] * func(xf[i]);
            result += err;

            LOG_F(7,"Relative Error = %e, Absolute Error = %e",std::abs(err/result),std::abs(err));
            if(std::abs(err/result) < rerr && std::abs(err) < aerr) break;

            if(i > 5 && result == 0) {
                DLOG_F(INFO,"OgataQuad: Result seems to be zero");
                err = 0;
                return 0;
            }
        }
       
        err = std::abs(err);
        LOG_IF_F(WARNING,i==N,"OgataQuad: Precision of %e reached, requested rerr = %e, aerr = %e",err,rerr,aerr);

        DLOG_F(INFO,"OgataQuad: Result = %e +/- %e", result, err);
        DLOG_F(INFO,"Number of function evals: %d", i);

        return result;
    }
}
