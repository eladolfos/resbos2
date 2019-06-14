#ifndef VEGAS_HH
#define VEGAS_HH

#include <stdint.h>
#include <vector>
#include <future>
#include <algorithm>
#include <fstream>
#include <cmath>
#include <iostream>
#include <map>

#include "ResBos/AdaptiveMap.hh"
#include "ResBos/Random.hh"

namespace IO {
    class Settings;
}

class KBNSummation{
    public:
        KBNSummation(): sum{0}, correction{0} { };
        inline double GetSum() noexcept {return sum + correction;};
        void AddTerm(double value) noexcept;
        inline void Reset() noexcept {sum = 0; correction = 0;} ;
    private:
        double sum, correction;
};

using VegasPt = std::array<double,2>;
using VegasBatch = std::vector<double>;
using VegasBatch2D = std::vector<std::vector<double>>;

class VegasResult {
    public:
        VegasResult(size_t size_, bool weighted_ = true);
        void Update(VegasBatch, VegasBatch2D);
        std::vector<VegasPt> GetResult() const {return result;}
        VegasPt GetResult(const size_t& i) const {return result[i];}
        bool Converged(const double& rtol, const double& atol) const;

    private:
        VegasBatch mean;
        VegasBatch2D var;
        std::vector<VegasPt> result;
        size_t size;
        bool weighted;
}

class Vegas {
    public:
        Vegas(const Utility::AdaptiveMap, const IO::Settings&);
        void Set(const IO::Settings&);
        void Set(std::map<std::string,std::string>&);
        std::string Settings(const size_t& ngrid=0);
        VegasPt Random(std::vector<double>&, std::vector<double>& y_);

        VegasPt operator ()(const std::function<double(double*,double)>&);
        std::vector<VegasPt> operator ()(
                const std::function<std::vector<double>(double*,double)>&);
        
    private:
        static void SynchronizeMPI();

        void Setup();
        void FillSigF(const std::function<double(std::vector<double>)>&,
                      size_t hcubeBase, size_t hcubeBatch);
        void FillSigF(const std::function<std::vector<double>(std::vector<double>)>&,
                      size_t hcubeBase, size_t hcubeBatch);
        int GetMPIRank();
        int mpiRank;
        std::vector<double> sigF;
        VegasBatch jac, fdv2;
        VegasBatch2D x, y; 
        std::vector<int> nevalHCube;
        double sumSigF;
        Utility::AdaptiveMap map;
        size_t neval, nitn, maxinc, nHCubeBatch, maxHCube, maxNevalHCube, minNevalHCube;
        size_t ndims, nstrats, nincrements, nhCube;
        double alpha, beta, rtol, atol;
        bool adapt, adaptErrors, sync;
        VegasResult result;
};

/*
class Vegas{
    public:
        Vegas(const size_t&, const int&, const int&, const int&, const int&) noexcept;
        virtual ~Vegas();

        void SetRange(std::vector<double>,std::vector<double>);
        void SetInit(int init_) noexcept {init = init_;}
        void SetItmx(int itmx_) noexcept {itmx = itmx_;}
        inline void SetNCalls(int nCalls) noexcept {ncall = nCalls;};

        double VEGAS(std::function<double(double*,double)> f) noexcept;
        double GetResult() {return result;}
        double GetError() {return sd;}

    private:
        std::mutex GridRefine, RandomNumber;
        static const int nGrid = 10;
        static const int ndmx = 100;
        void rebin(double ra, int j) noexcept;
        void threadIntegrate(int calls, int iThread) noexcept;
        std::function<double(double*,double)> func;
        std::vector<Random> rand;
        Random random;
        int ndo, nd, ng, npg, kd[ndmx];
        const size_t nDim;
        int init, mds, itmx, ncall, nprn, refine;
        double alph, wgt, chi2a, avgi;
        double dxg, dv2g, xjac, dx[ndmx], xu[ndmx], xl[ndmx];
        double ti, tsi, D[ndmx][ndmx], Di[ndmx][ndmx], fb, f2b, calls, ti2;
        double cd[ndmx][ndmx];
        double x[ndmx], xi[ndmx][ndmx], f, f2, sd, xo, xn, dt[ndmx], rc, r[ndmx];
        int ia[ndmx], it, ndm, xnd, kg[ndmx];
        double si, si2, schi, swgt;
        double inCall, fun2;
        double sint2, sint, result;
        unsigned nCubes, nCubeNpg;
        int nThreads, ndThread;
        std::vector<double> tsiThreads, tiThreads;
        std::vector<std::vector<std::vector<double>>> DThreads;
        int totCalls;

        KBNSummation sfun, sfun2, d[ndmx][ndmx], di[ndmx][ndmx];
        
};

uint64_t next(uint64_t x);
*/
#endif
