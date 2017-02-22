#ifndef ELECTROWEAK_HH
#define ELECTROWEAK_HH

#include <map>

// List of the allowed choices for EW Schemes
enum class ElectroweakScheme{
    OnShell,
    GMu,
    LowEnergy,
    MSBar,
    ZFitter
};

// List of parameters that are needed for the EW sector
enum class ElectroweakParams{
    GF,
    Alpha,
    mW,
    mZ,
    mH,
    sin2w,
    sin2wl,
    sin2wd,
    sin2wu,
    mT
};

// Class to contain the calculation of the CKM Matrix
class CKM{
    public:
        inline constexpr double GetCKM(int i, int j){ return CKMMat[3*i+j]; };
    private:
        static constexpr double kmL = 0.2257, kmA = 0.814, kmEta = 0.349, kmRho = 0.135;
        static constexpr double vUD = pow(1.0-pow(kmL,2)/2.0-pow(kmL,4)/8,2);
        static constexpr double vUS = pow(kmL,2);
        static constexpr double vUB = pow(kmA*pow(kmL,3),2)*(pow(kmRho,2)+pow(kmEta,2));
        static constexpr double vCD = pow(-kmL+0.5*kmA*kmA*pow(kmL,5)*sqrt(pow(1-2.0*kmRho,2)+pow(kmEta,2)),2);
        static constexpr double vCS = pow(1.0-pow(kmL,2)/2.0-pow(kmL,4)/8*(1+4*pow(kmA,2)),2);
        static constexpr double vCB = pow(kmA*kmL*kmL,2);
        static constexpr double vTD = 1-vUD-vCD;
        static constexpr double vTS = 1-vUS-vCS;
        static constexpr double vTB = 1-vUB-vCB;
        static constexpr double CKMMat[9] = {vUD, vUS, vUB, vCD, vCS, vCB, vTD, vTS, vTB};
};

// Class to setup and calculate the EW parameters based on an input scheme.
class Electroweak{
    public:
        Electroweak(ElectroweakScheme scheme,std::map<ElectroweakParams,double> inputParams);
        inline double GetGF() { return EWParams[ElectroweakParams::GF]; };
        double GetEwAlpha(const double scale);
        double GetSw2(const double scale);
    private:
        std::map<ElectroweakParams,double> EWParams;
        void CalcLowEnergyParams(std::map<ElectroweakParams,double> inputParams);
        void CalcMSBarParams(std::map<ElectroweakParams,double> inputParams);
        void CalcZFitterParams(std::map<ElectroweakParams,double> inputParams);
        void CalcOnShellParams(std::map<ElectroweakParams,double> inputParams);
        void CalcGMuParams(std::map<ElectroweakParams,double> inputParams);
};

#endif
