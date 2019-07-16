#ifndef PYRESBOS_HH
#define PYRESBOS_HH

#include <memory>
#include <string>
#include <vector>

namespace ResBos {

class ResBos;

class pyResbos {
    public:
        pyResbos(std::string);
        double MatrixElement(std::vector<double>) {};
        std::vector<double> MatrixElementVec(int, int, double*) {};

        double Resummation(std::vector<double>);
        std::vector<double> ResummationVec(int, int, double*) {};

    private:
        std::shared_ptr<ResBos> resbos;
};

}

#endif
