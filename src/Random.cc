#include <cmath>
#include <cfloat>

#include "ResBos/Random.hh"

Random::Random() {
    std::random_device rd;
    mt.seed(rd());
    dist = std::uniform_real_distribution<>(0.0,std::nextafter(1.0,std::numeric_limits<double>::max()));
}

Random::Random(const int& seed) {
    mt.seed(seed);
    dist = std::uniform_real_distribution<>(0.0,std::nextafter(1.0,std::numeric_limits<double>::max()));
}

void Random::Seed(const int& seed) {
    mt.seed(seed);
    dist = std::uniform_real_distribution<>(0.0,std::nextafter(1.0,std::numeric_limits<double>::max()));
}

std::vector<double> Random::Get(const unsigned int& n) {
    std::vector<double> result(n);
    for(unsigned int i = 0; i < n; ++i) result.push_back(dist(mt));
    return result;
}

double Random::Get() {
    return dist(mt);
}
