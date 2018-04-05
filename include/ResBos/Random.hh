#ifndef RANDOM_HH
#define RANDOM_HH

#include <random>
#include <vector>
#include <limits>

class Random {
    public:
        Random();
        Random(const int&);
        void Seed(const int&);
        std::vector<double> Get(const unsigned int&);
        double Get();

    private:
        std::mt19937 mt;
        std::uniform_real_distribution<> dist;
};

#endif
