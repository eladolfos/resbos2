#ifndef HOPPETINTERFACE_HH
#define HOPPETINTERFACE_HH

#include <map>
#include <unordered_map>
#include <mutex>
#include <tuple>

typedef std::tuple<double,double,int> key_Hoppet;

struct HoppetHash : public std::unary_function<key_Hoppet, std::size_t> {
    std::size_t operator()(const key_Hoppet &k) const {
        size_t h1 = std::hash<double>()(std::get<0>(k));
        size_t h2 = std::hash<double>()(std::get<1>(k));
        size_t h3 = std::hash<double>()(std::get<2>(k));
        return h1 ^ h2 ^ h3;
    }
};

struct HoppetEqual : public std::binary_function<key_Hoppet, key_Hoppet, bool> {
    bool operator()(const key_Hoppet &v0, const key_Hoppet &v1) const {
        return (std::get<0>(v0) == std::get<0>(v1) &&
                std::get<1>(v0) == std::get<1>(v1) &&
                std::get<2>(v0) == std::get<2>(v1) );
    }
};

typedef std::map<const key_Hoppet,std::map<int,double>> ConvMap;

class Process;

class Hoppet{
    public:
        Hoppet(Process *p);
        std::map<int,double> GetConvolution(double Q, double x, int i, int j, int k);
        void SwitchSet(Process *p, int i);
    private:
        std::mutex hoppetMutex;
        ConvMap ConvolutionMap;
};

#endif
