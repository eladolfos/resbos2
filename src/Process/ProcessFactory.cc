#include "ResBos/Process.hh"

#include <iostream>

#ifdef DEBUG
#define LOGGING_LEVEL_1
#endif

#include "ResBos/Logger.hh"

namespace ResBos {

ProcessFactory& ProcessFactory::Instance() {
    static ProcessFactory factory = ProcessFactory();
    return factory;
}

bool ProcessFactory::Register(const std::string name, 
                              ProcessFactory::TCreateMethod funcCreate) {
    auto it = methods.find(name);
    if(it == methods.end()) {
        methods[name] = funcCreate;
//        LOG("Registered Process: " + name);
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
