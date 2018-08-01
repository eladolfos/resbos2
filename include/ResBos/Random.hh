#ifndef RANDOM_HH
#define RANDOM_HH

#include <random>
#include <vector>
#include <limits>
#include <algorithm>

class Random {
    public:
        Random();
        Random(const int&);
        virtual ~Random() {}

        virtual void Seed(const int&);
        virtual std::vector<double> Get(const unsigned int&);
        virtual double Get();

    private:
        std::mt19937 mt;
        std::uniform_real_distribution<> dist;
};

#endif
