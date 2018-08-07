#include "ResBos/Process.hh"

#include <iostream>

namespace ResBos {

std::map<std::string, ProcessFactory::TCreateMethod> ProcessFactory::methods;

bool ProcessFactory::Register(const std::string name, 
                              ProcessFactory::TCreateMethod funcCreate) {
    auto it = methods.find(name);
    if(it == methods.end()) {
        methods[name] = funcCreate;
        return true;
    }
    return false;
}

std::unique_ptr<Process> ProcessFactory::Create(const std::string& name, ResBos* r, const IO::Settings &s) {
    auto it = methods.find(name);
    if(it != methods.end())
        return it->second(r,s);

    return nullptr;
}

}
