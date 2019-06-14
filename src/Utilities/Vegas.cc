/***************************************************************************
 * Class designed to preform the VEGAS integration algorithm.
 * Contains: Function for VEGAS integration and other necessary functions
 * Inputs: Function to integrate, number of iterations, number of event calls
 * Output: Integrated result, uncertainty
 *
 * The code has been modified to use c++11 threads in order to speed up the
 * code for functions that take a lot of time to evaluate.
 **************************************************************************/

#include "ResBos/Vegas.hh"
#include "ResBos/Random.hh"
#include <stdexcept>
#include <chrono>
#include <ctime>
#include <algorithm>
#include <iomanip>

VegasResult::VegasResult(size_t size_, bool weighted_) : size(size_), weighted(weighted_) {
    mean.resize(size);
    var.resize(size);
    for(auto &i : var) 
        i.resize(size);
    n = 0;
}

void VegasResult::Update(VegasBatch mean_, VegasBatch2D var_) {
    if(weighted) {

    } else {
        for(size_t i = 0; i < size; ++i) {
            n += 1;
            mean[i] += mean_[i];
            mean[i] /= n;
            for(size_t j = 0; j < size; ++j) {
                var[i][j] += var_[i][j];
                var[i][j] /= (n*n);
            }
        }
    }
}

bool VegasResult::Converged(const double& rtol, const double& atol) const {
    for(size_t i = 0; i < size; ++i) {
        if(std::sqrt(var[i][i]) > rtol + atol*std::abs(mean[i])) return false;
    }
    return true;
}

/*
Vegas::Vegas(const size_t& dim, const int& iseed, const int& itmax, const int& calls, const int& nThreads_) noexcept :
        nDim{dim}, itmx{itmax}, ncall{calls}, nThreads{nThreads_} { ///Vegas initialization function
    for(int iThread = 0; iThread < nThreads; ++iThread) rand.push_back(Random(iseed+iThread));
    init = 0;
    mds = 1;
    nprn = 0;
    alph = 1.5;
}

void Vegas::SetRange(std::vector<double> low, std::vector<double> high){ ///Set the range of the variables to integrate over
    if(low.size() != nDim || high.size() != nDim) throw std::runtime_error("Vegas: Integration dimension is inconsistent with ranges given");
    for(size_t i = 0; i < nDim; i++) {
        xl[i] = low[i];
        xu[i] = high[i];
    }
}

double Vegas::VEGAS(std::function<double(double*,double)> inFunc) noexcept{ ///Main function for vegas integration
    func = inFunc;
    int k;

    mds = 0;
    if(init <= 0) ///Entry point for a fresh integration
    {
        ndo = 1;
        for(size_t iDim = 0; iDim<nDim; iDim++)
        {
            xi[iDim][0]=1.0;
        }

        if(alph < 0.0001) alph=1.5;
    }

    if(init <= 1) ///Entry point for using the previous grid for a detailed run
    {
        it=0;
        si=0;
        si2=si;
        swgt=si;
        schi=si;
    }

    if(init <= 2){ ///Entry point for adding more points to a previous call to this function
        nd=static_cast<int>(ndmx);
        ng=1;
        if(mds != 0){ ///Preform stratified sampling
            ng=int(pow(ncall/2.0+0.25,1.0/nDim));
            mds=1;
            if(2*ng-static_cast<int>(ndmx) >= 0){
                mds=-1;
                npg=ng/static_cast<int>(ndmx)+1;
                nd=ng/npg;
                ng=npg*nd;
            }
        }
        nCubes = pow(ng,nDim);
        npg=std::max((int)(ncall/nCubes),2);
        calls=(double)npg*(double)nCubes;
        dxg=1.0/ng;
        dv2g=pow(calls*pow(dxg,nDim),2)/npg/npg/(npg-1.0);
        xnd=nd;
        dxg*=xnd;
        xjac=1.0/calls;
        for(size_t iDim = 0; iDim < nDim; iDim++){
            dx[iDim]=xu[iDim]-xl[iDim];
            xjac*=dx[iDim];
        }
        if(nd != ndo){
            for(int i = 0; i < std::max(nd,ndo); i++) r[i]=1.0;
            for(size_t iDim = 0; iDim < nDim; iDim++) rebin(double(ndo)/double(xnd),iDim);
            ndo = nd;
        }
        if(nprn >= 0){
            std::cout << std::left << std::setw(12) << "Iteration" << std::setw(24) <<  "Integral" << std::setw(26) <<  "Accumulated Integral" << std::setw(13) <<
                "Chi**2/it" << std::setw(22) <<  "Time for Iteration" << std::endl;
        }
    }

    //parallelization code
    std::vector<std::future<void>> futures(nThreads);
    auto boundIntegrate = [this](int calls, int iThread){ return threadIntegrate(calls,iThread); };

    for(it=0; it<itmx; it++){
        ti=0.0;
        tsi=ti;
        for(size_t iDim = 0; iDim < nDim; iDim++){
            kg[iDim]=1;
            for(int i = 0; i < static_cast<int>(ndmx); i++){
                D[iDim][i]=0.0;
                Di[iDim][i]=0.0;
            }
        }
        std::chrono::time_point<std::chrono::system_clock> start, end; //used for calculating the time for each iteration
        std::chrono::duration<double> elapsedTime;
        for(;;){
            //reset all the values for each iteration
            fb = 0;
            f2b = 0;
            sfun.Reset();
            sfun2.Reset();
            for(size_t i = 0; i < nDim; i++){
                for(int j = 0; j < static_cast<int>(ndmx); j++){
                    d[i][j].Reset(); 
                    d[i][j].Reset();
                }
            }

            int threadCalls = npg/nThreads;

            //calculate npg function evaluations over nThreads, and calculate the time it took to preform all the function calls
            start = std::chrono::system_clock::now();
            for(int iThread = 0; iThread < nThreads; iThread++){
                futures[iThread] = std::async(std::launch::async,boundIntegrate,threadCalls,iThread);
            }

            for(int iThread = 0; iThread < nThreads; iThread++){
                futures[iThread].get();
            }
            end = std::chrono::system_clock::now();
            elapsedTime = end-start;

            for(size_t iDim = 0; iDim < nDim; iDim++){
                for(int i = 0; i < static_cast<int>(ndmx); i++){
                    D[iDim][i] = d[iDim][i].GetSum();
                    Di[iDim][i] = di[iDim][i].GetSum();
                }
            }

            fb = sfun.GetSum();
            f2b = sqrt(sfun2.GetSum()*npg);
            f2b = (f2b-fb)*(f2b+fb);
            if(f2b <= 0.0) f2b= TINY;
            ti += fb;
            tsi += f2b;

            if(mds < 0) {
                for(size_t iDim = 0; iDim < nDim; iDim++) D[iDim][ia[iDim]] += f2b;
            }

            for( k = nDim-1; k >= 0; k--) {
                kg[k] = kg[k]%ng;
                if(++kg[k] != 1) break;
            }
            if(k < 0) break;
        }

        //calculate the value of the integral for this iteration and the accumulated total value
        tsi *= dv2g;
        wgt = 1.0/tsi;
        si += wgt*ti;
        schi += wgt*ti*ti;
        swgt += wgt;
        avgi = si/swgt;
        chi2a = std::max((schi-si*avgi)/(it+0.01),0.0);
        sd = sqrt(1/swgt);
        tsi = sqrt(tsi);
        if(nprn>=0){
            std::cout << std::left << std::setw(12) << it+1 << std::setw(8) << ti << " +/- " << std::setw(11) << tsi << std::setw(8) << avgi << std::setw(5) << " +/-" 
                << std::setw(13) << sd << std::setw(13) << chi2a << std::setw(23) << elapsedTime.count() << std::endl;
            if(nprn>0){
                for(size_t j = 0; j < nDim; j++){
                    for(int i = 0; i < nd; i++){
                        std::cout << j <<"\t" << i << "\t" <<  xi[j][i] << "\t" << Di[i][j] << "\t" << D[i][j] << std::endl;
                    }
                }
            }
        }

        //Refine the grid
        for(size_t j = 0; j < nDim; j++){
            xo=D[j][0];
            xn=D[j][1];
            D[j][0]=(xo+xn)/2.0;
            dt[j]=D[j][0];
            for(int i = 2; i < nd; i++){
                rc=xo+xn;
                xo=xn;
                xn=D[j][i];
                D[j][i-1]=(rc+xn)/3.0;
                dt[j]+=D[j][i-1];
            }
            D[j][nd-1]=(xn+xo)/2.0;
            dt[j]+=D[j][nd-1];
        }
        for(size_t j = 0; j < nDim; j++){
            rc=0;
            for(int i = 0; i < nd; i++){
                if(D[j][i] < TINY) D[j][i] = TINY;
                r[i]=pow((1.0-D[j][i]/dt[j])/(log(dt[j])-log(D[j][i])),alph);
                rc+=r[i];
            }
            rebin(rc/xnd,j);
        }
    }

    return avgi;
}

void Vegas::rebin(double ra, int j) noexcept{ ///Refine the grid to improve the accuracy of the integration
    int i;
    int k=0;
    double dr = 0.0, xn = 0.0, xo = 0.0;
    double xin[static_cast<int>(ndmx)];

    for(i=0; i < nd-1; i++){
        while(ra > dr) {
            dr += r[(++k)-1];
        }
        if(k>1) xo=xi[j][k-2];
        xn=xi[j][k-1];
        dr -= ra;
        xin[i]=xn-(xn-xo)*dr/r[k-1];
    }
    for(i=0; i<nd-1;i++) xi[j][i]=xin[i];
    xi[j][nd-1]=1.0;
}

void Vegas::threadIntegrate(int nCubes, int iThread) noexcept{ ///Preforms the part of the function desired to be calculated in parallel
    double lwgt, lxn, lxo, lrc, lx[nDim], lf, lf2;
    int lia[nDim];

    //Loop over the number of calls that need to be made in each thread
    std::vector<double> xArr;
    for(int call = 0; call < nCubes; call++){         
        lwgt = xjac;

        //Obtain random number for this iteration, the random number generator is not thread safe,
        //and therefore needs to be surrounded by a mutex
        xArr = rand[iThread].Get(nDim);

        //Loop over the number of dimensions inside the integral
        for(size_t iDim = 0; iDim < nDim; iDim++){
            lxn = (kg[iDim]-xArr[iDim])*dxg+1.0;
            lia[iDim] = std::max(std::min((int)lxn,static_cast<int>(ndmx)),1);
            if(lia[iDim] > 1) {
                lxo = xi[iDim][lia[iDim]-1] - xi[iDim][lia[iDim]-2];
                lrc = xi[iDim][lia[iDim]-2] + (lxn-lia[iDim])*lxo;
            } else {
                lxo = xi[iDim][lia[iDim]-1];
                lrc = (lxn-lia[iDim])*lxo;
            }
            lx[iDim] = xl[iDim] + lrc*dx[iDim]; 
            lwgt *= lxo*xnd;
        }
        //Calculate the function value and multiple by its weight for the total integral
        lf=lwgt*func(lx,lwgt);
        lf2=lf*lf;

        //Add the results for this function call to the variables containing the total results
        //Note: This has to be done in a thread safe way to ensure the correct results
        std::lock_guard<std::mutex> GridLock(GridRefine);
        sfun.AddTerm(lf);
        sfun2.AddTerm(lf2);
        for(size_t iDim = 0; iDim < nDim; iDim++){
            di[iDim][lia[iDim]].AddTerm(lf);
            if(mds >= 0) {
                d[iDim][lia[iDim]].AddTerm(lf2);
            }
        }
    }
}*/



//Below are functions for preforming the modified Kahan Summation, to ensure that the number of threads does
//not effect the result for a fixed random seed
void KBNSummation::AddTerm(double value) noexcept { ///Function to add a value to the sum that is being calculated and keep the correction term
    double t = sum + value;
    if(std::abs(sum) >= std::abs(value)){
        correction += ((sum - t) + value);
    } else {
        correction += ((value - t) + sum);
    }
    sum = t;
}

