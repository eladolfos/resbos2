#ifndef ENUMS_HH
#define ENUMS_HH

//Enumerate the calculation enums
enum class GridType {Tot, Resum, Asym, DelSig};
enum class Scheme {CFG, CSS}; 
enum class Conv {C, C1, C2, C1P1, C1P1P1, C1P2, C2P1, G1, G1P1}; 
enum class ConvValues {F, P1F, P2F, P3F, P1P1F, P1P1P1F, P1P2F, P2P1F,
                       C1F, C1P1F, C1P2F, C1P1P1F, C2F, C2P1F, G1F, G1P1F}; 
enum class NonPertEnum {BLNY,SIYY,Gaussian};

// Enumerate the process enums
enum class BeamType {p,pb,Cu};
enum class InitialState {qq,gg};

// Enumerate the different variations
enum class VarType {PDF,Scale};

// Enumerate the different EW schemes implemented
enum class EWInputs {GFMWMZ,AMWMZ,ASWMZ,ASWGF,AGFMZ,EMWMZ,ESWMZ,ESWGF};
enum class EWMassScheme {OnShell,PoleScheme,ComplexMass};

// Compare grid type to letter from saved grid
inline GridType ToGridType(const char s) {
    if(s == 'T') return GridType::Tot;
    else if(s == 'R') return GridType::Resum;
    else if(s == 'A') return GridType::Asym;
    else if(s == 'D') return GridType::DelSig;
}

#endif
