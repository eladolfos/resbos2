#include "ResBos/Calculation.hh"

#include <iostream>

namespace ResBos {

std::map<std::string, CalculationFactory::TCreateMethod> CalculationFactory::methods;

bool CalculationFactory::Register(const std::string name,
                                  CalculationFactory::TCreateMethod funcCreate) {
    auto it = methods.find(name);
    if(it == methods.end()) {
        methods.insert(std::make_pair(name,funcCreate));
        return true;
    }
    return false;
}

std::unique_ptr<Calculation> CalculationFactory::Create(const std::string& name) {
    auto it = methods.find(name);
    if(it != methods.end())
        return it -> second();

    return nullptr;
}

}
