#include <functional>

#include "ResBos/Utility.hh"
#include "ResBos/loguru.hpp"
#include "ResBos/BesselZeros.hh"

namespace Utility {
    inline double psi(const double& t) {
        return t*tanh(M_PI*sinh(t)/2);
    }

    inline double psip(const double& t) {
        return (M_PI*t*cosh(t)+sinh(M_PI*sinh(t)))/(1+cosh(M_PI*sinh(t)));
    }

    OgataQuad::OgataQuad() {
        h = 1E-2;
        init();
    }

    void OgataQuad::init() {
        for(auto zero : besselZero) {
            const double z = zero/M_PI;
            weights.push_back(2/pow(j1(zero),2)/M_PI/M_PI/z);
        }

        N = size_t(M_PI/h) < nBesselJ ? size_t(M_PI/h) : nBesselJ;
        LOG_IF_F(WARNING, N == nBesselJ, "OgataQuad: Number of zeros required greater than tabled zeros.");
    }
            
    void OgataQuad::SetStep(double _h) {
        h = _h;
        N = size_t(M_PI/h) < nBesselJ ? size_t(M_PI/h) : nBesselJ;
        LOG_IF_F(WARNING, N == nBesselJ, "OgataQuad: Number of zeros required greater than tabled zeros.");
    }

    double OgataQuad::GetParams(std::function<double(const double&)> func, double start, const double& decrement, const double& rtol, const double& atol, const size_t& maxiter) {
        if(start >= 1) throw std::runtime_error("OgataQuad: Invalid starting value for h, must be less than 1");

        size_t iter = 0;
        double err;
        SetStep(start);
        double res = Transform(func,err,rtol,atol);
        double res2 = 2*res + 10;

        std::cout << res << " " << std::abs((res-res2)/res) << std::endl; 
        while(std::abs((res - res2)/res) > rtol && iter < maxiter) {
            iter++;
            start /= decrement;
            SetStep(start);
            res2 = res;
            res = Transform(func,err,rtol,atol);
            std::cout << res << " " << std::abs((res-res2)/res) << std::endl;
        }

        if(iter == maxiter) 
            throw std::runtime_error("OgataQuad: Max iteration reached while checking for convergence");

        return start * decrement;
    }

    double OgataQuad::Transform(std::function<double(const double&)> func, double& err, const double& rerr, const double& aerr) const {
        double result = 0;
        size_t i;
        for(i = 0; i < N; ++i) {
            double x = M_PI*psi(h*besselZero[i]/M_PI)/h;
            LOG_F(9,"x[%d] = %e",i,x);
            err = M_PI * weights[i] * func(x) * psip(h*besselZero[i]/M_PI);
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

    std::vector<double> OgataQuad::Transform(std::function<std::vector<double>(const double&)> func, std::vector<double>& err, const double& rerr, const double& aerr) const {
        const size_t fsize = func(1.0).size();
        std::vector<double> result(fsize);
        size_t i;
        double max_rerr, max_aerr;
        for(i = 0; i < N; ++i) {
            double x = M_PI*psi(h*besselZero[i]/M_PI)/h;
            LOG_F(9,"x[%d] = %e",i,x);
            std::vector<double> tmp = func(x);
            for(size_t j = 0; j < fsize; ++j) {
                err[j] = M_PI * weights[i] * tmp[j] * psip(h*besselZero[i]/M_PI);
                result[j] += err[j];
            }

            max_rerr = *std::max_element(err.begin(),err.end());
            std::vector<double> aerr_(fsize);
            std::transform(err.begin(),err.end(),result.begin(),std::back_inserter(aerr_),std::divides<double>());
            max_aerr = *std::max_element(aerr_.begin(),aerr_.end());
            LOG_F(7,"Relative Error = %e, Absolute Error = %e",std::abs(max_rerr),std::abs(max_aerr));
            if(std::abs(max_rerr) < rerr && std::abs(max_aerr) < aerr) break;
        }
       
        LOG_IF_F(WARNING,i==N,"OgataQuad: Precision of %e reached, requested rerr = %e, aerr = %e",max_aerr,rerr,aerr);

        DLOG_F(INFO,"OgataQuad: Result = %e +/- %e", result[0], err[0]);
        DLOG_F(INFO,"Number of function evals: %d", i);

        return result;
    }
}
