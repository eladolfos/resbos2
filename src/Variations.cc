#include "Variations.hh"

namespace Calc {
    void Variation::SetType(std::string name) {
        if(name.find("PDF")!=name.npos) type = VarType::PDF;
        else if(name.find("Scale")!=name.npos) type = VarType::Scale;
        else throw std::runtime_error("Variations: Invalid variation requested");
    }
}
