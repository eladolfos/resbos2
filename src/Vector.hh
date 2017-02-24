#ifndef VECTOR_H
#define VECTOR_H

#include <vector>
#include <algorithm>
#include <functional>
#include <numeric>

// Templates for simplicity
template<typename T>
std::vector<T> operator*(const std::vector<T>& x, const std::vector<T>& y){
    assert(x.size()==y.size());
    std::vector<T> result;
    result.reserve(x.size());

    std::transform(x.begin(),x.end(),y.begin(),std::back_inserter(result),std::multiplies<T>());

    return result;
}

template<typename T>
std::vector<T> operator/(const std::vector<T>& x, const std::vector<T>& y){
    assert(x.size()==y.size());
    std::vector<T> result;
    result.reserve(x.size());

    std::transform(x.begin(),x.end(),y.begin(),std::back_inserter(result),std::divides<T>());

    return result;
}

template<typename T>
std::vector<T> operator+(const std::vector<T>& x, const std::vector<T>& y){
    assert(x.size()==y.size());
    std::vector<T> result;
    result.reserve(x.size());

    std::transform(x.begin(),x.end(),y.begin(),std::back_inserter(result),std::plus<T>());

    return result;
}

template<typename T>
std::vector<T> operator-(const std::vector<T>& x, const std::vector<T>& y){
    assert(x.size()==y.size());
    std::vector<T> result;
    result.reserve(x.size());

    std::transform(x.begin(),x.end(),y.begin(),std::back_inserter(result),std::minus<T>());

    return result;
}

template<typename T>
std::vector<T> pow(const std::vector<T>& x, const int power){
    for(int i = 0; i < power; i++) {
        std::transform(x.begin(),x.end(),x.begin(),x.begin(),std::multiplies<T>());
    }

    return x;
}

template<typename T>
std::vector<T> sqrt(const std::vector<T>& x){
    std::transform(x.begin(),x.end(),x.begin(),std::ptr_fun<double, double>(sqrt));

    return x;
}

double sum(const std::vector<double>& x) {
    return std::accumulate(x.begin(),x.end(),0.0);
}

#endif
