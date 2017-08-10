#include "Variations.hh"

namespace Calc {
    void Variation::SetType(std::string name) {
        if(name.find("PDF")!=name.npos) type = VarType::PDF;
        else if(name.find("Scale")!=name.npos) type = VarType::Scale;
        else throw std::runtime_error("Variations: Invalid variation requested");
    }
    
    void Variation::SetPDF(int iPDF) {
        this -> iPDF = iPDF; 
        C1 = C2 = C3 = muF = muR = 0;
    }

    void Variation::SetScales(double x, double y, double z) {
        if(z == 0) {
            muF = x;
            muR = y;
            C1 = C2 = C3 = 0;
        } else {
            C1 = x;
            C2 = y;
            C3 = z;
            muF = muR = 0;
        }
        iPDF = 0;
    }

    void Variation::SetPostfix() {
        if(iPDF != 0) postfix = "PDFVar_" + std::to_string(iPDF);
        else if(C1 != 0) postfix = "ScaleVar_C1_" + std::to_string(C1) + "_C2_" + std::to_string(C2) + "_C3_" + std::to_string(C3);
        else if(muF != 0) postfix = "ScaleVar_muF_" + std::to_string(muF) + "_muR_" + std::to_string(muR);
    }
}
