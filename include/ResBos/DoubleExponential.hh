#ifndef DOUBLEEXPONENTIAL_HH
#define DOUBLEEXPONENTIAL_HH

#include <algorithm>
#include <array>
#include <cmath>

#include "ResBos/BaseIntegrator.hh"
#include "ResBos/Utility.hh"

namespace Utility {

// by Xeo, from https://stackoverflow.com/a/13294458/420683
template<size_t... Is> struct seq{};
template<size_t N, size_t... Is>
struct gen_seq : gen_seq<N-1, N-1, Is...>{};
template<size_t... Is>
struct gen_seq<0, Is...> : seq<Is...>{};


// Generator functions
// by dyp, from https://stackoverflow.com/a/19016627/9201027
template<class Generator, size_t... Is>
constexpr auto generate_array_helper(Generator g, seq<Is...>)
-> std::array<decltype(g(size_t{}, sizeof...(Is))), sizeof...(Is)> {
    return {{g(Is, sizeof...(Is))...}};
}

template<size_t tcount, class Generator>
constexpr auto generate_array(Generator g) 
-> decltype(generate_array_helper(g, gen_seq<tcount>{})) {
    return generate_array_helper(g, gen_seq<tcount>{});
}

// constexpr for exp using a Taylor series expansion
constexpr double cexp(const double &x) {
    return 1  + x + ipow(x, 2)/factorial<size_t>(2) + ipow(x, 3)/factorial<size_t>(3)
        + ipow(x, 4)/factorial<size_t>(4) + ipow(x, 5)/factorial<size_t>(5)
        + ipow(x, 6)/factorial<size_t>(6) + ipow(x, 7)/factorial<size_t>(7)
        + ipow(x, 8)/factorial<size_t>(8) + ipow(x, 9)/factorial<size_t>(9)
        + ipow(x, 10)/factorial<size_t>(10) + ipow(x, 11)/factorial<size_t>(11)
        + ipow(x, 12)/factorial<size_t>(12) + ipow(x, 13)/factorial<size_t>(13)
        + ipow(x, 14)/factorial<size_t>(14) + ipow(x, 15)/factorial<size_t>(15);
}

// Setup abscissa and weights for Double Exponential integration
constexpr size_t _phases = 6;
constexpr size_t _size = 6*1<<_phases;

struct DEPoint {
    double abscissa;
    double weights; 
};

constexpr double t2(const size_t &k) {
    return cexp(static_cast<double>(k)/ipow(2.0,_phases));
}

constexpr double u1(const size_t &k) {
    return 0.5*M_PI/2.0*(t2(k)+1.0/t2(k));
}

constexpr double t3(const size_t &k) {
    return cexp(0.5*M_PI/2.0*(t2(k)-1.0/t2(k)));   
}

constexpr double t4(const size_t &k) {
    return 0.5*(t3(k)+1.0/t3(k));   
}

constexpr double GetAbcs(const size_t &k) {
    return 1.0/(t3(k)*t4(k));
}

constexpr double GetWeight(const size_t &k) {
    return u1(k)/(t4(k)*t4(k));
}

constexpr DEPoint GeneratePoint(size_t curr, size_t){
    return { GetAbcs(curr) , GetWeight(curr)};
}

// Table for Double Exponential integration
static constexpr auto table = generate_array<_size>(GeneratePoint);

class DoubleExponential : public BaseIntegrator {
    public:
        DoubleExponential(bool cache=false) : BaseIntegrator(cache) {}
        DoubleExponential(const FunctionD &func, bool cache=false) : BaseIntegrator(func, cache) {}
        DoubleExponential(const FunctionVD &func, bool cache=false) 
            : BaseIntegrator(func, cache) {}

        double Integrate(const double&, const double&, double&, double&);
        std::vector<double> IntegrateVec(const double&, const double&,
                                         double&, double&);

    private:
};

}

#endif
