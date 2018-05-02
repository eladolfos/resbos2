#ifndef ENUMS_HH
#define ENUMS_HH

//Enumerate the calculation enums
enum class GridType {Tot, Resum, Asym, DelSig};
enum class Scheme {CFG, CSS}; 
enum class Conv {C, C1, C2, C1P1, C1P1P1, C1P2, C2P1, G1, G1P1}; 
enum class ConvValues {Fi, Fj, P1Fi, P1Fj, P2Fi, P2Fj, P3Fi, P3Fj, P1P1Fi, P1P1Fj, P1P1P1Fi, P1P1P1Fj, P1P2Fi, P1P2Fj, P2P1Fi, P2P1Fj, 
                       C1Fi, C1Fj, C1P1Fi, C1P1Fj, C1P2Fi, C1P2Fj, C1P1P1Fi, C1P1P1Fj, C2Fi, C2Fj, C2P1Fi, C2P1Fj, G1Fi, G1Fj, G1P1Fi, G1P1Fj}; 
enum class NonPertEnum {BLNY,SIYY,Gaussian};

// Enumerate the process enums
enum class Beam {ppb,pp,pCu};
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
