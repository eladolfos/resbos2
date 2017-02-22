#include <cmath>

#include "Electroweak.hh"

double alphas(double x) {
    return 0;
}

typedef ElectroweakParams EWP;

// Chose between different input schemes
Electroweak::Electroweak(ElectroweakScheme scheme, std::map<EWP,double> inputParams){
    switch(scheme){
        case ElectroweakScheme::LowEnergy:
            CalcLowEnergyParams(inputParams);
            break;
        case ElectroweakScheme::MSBar:
            CalcMSBarParams(inputParams);
            break;
        case ElectroweakScheme::OnShell:
            CalcOnShellParams(inputParams);
            break;
        case ElectroweakScheme::ZFitter:
            CalcZFitterParams(inputParams);
        case ElectroweakScheme::GMu:
        default:
            CalcGMuParams(inputParams);
            break;
    }
}

// Calculation of non-input terms based on Low Energy Scheme
void Electroweak::CalcLowEnergyParams(std::map<EWP,double> inputParams){

}

// Calculation of non-input terms based on MSBar Scheme
void Electroweak::CalcMSBarParams(std::map<EWP,double> inputParams){

}

// Calculation of non-input terms using ZFitter
void Electroweak::CalcZFitterParams(std::map<EWP,double> inputParams){

}

// Calculation of non-input terms based on On-Shell Scheme
void Electroweak::CalcOnShellParams(std::map<EWP,double> inputParams){
    double alpha = EWParams[EWP::Alpha] = inputParams[EWP::Alpha];
    double mZ = EWParams[EWP::mZ] = inputParams[EWP::mZ];
    double mW = EWParams[EWP::mW] = inputParams[EWP::mW];
    double GF = EWParams[EWP::GF] = inputParams[EWP::GF];
    double mT = EWParams[EWP::mT] = inputParams[EWP::mT];
    double sw2 = EWParams[EWP::sin2w] = 1-pow(EWParams[EWP::mW]/EWParams[EWP::mZ],2);

    double ewDelA = 0.0591+40.0/9.0*alpha/M_PI*log(mZ/91.1875);
    double ewAmz = alpha/(1.0-ewDelA);
    double alpiMT  = alphas(mT)/M_PI;
    double ewDelRho = 3.0*GF*mT*mT/8/sqrt(2)/M_PI/M_PI*(1.0-2.0/3.0*(M_PI*M_PI/3+1.0)*alpiMT);
    double ewRho = 1.0/(1-ewDelRho);

    double a02 = M_PI*ewAmz/sqrt(2)/GF;
    double ewDelR = 1.0 - a02/mW/mW/sw2;
    double ewDelKA = ewDelA - ewDelR;
}

// Calculation of non-input terms based on GMu Scheme
void Electroweak::CalcGMuParams(std::map<EWP,double> inputParams){
    double alpha = EWParams[EWP::Alpha] = inputParams[EWP::Alpha];
    double GF = EWParams[EWP::GF] = inputParams[EWP::GF];
    double mZ = EWParams[EWP::mZ] = inputParams[EWP::mZ];
    double mT = EWParams[EWP::mT] = inputParams[EWP::mT];

    double ewDelA = 0.0591+40.0/9.0*alpha/M_PI*log(mZ/91.1875);
    double ewAmz = alpha/(1.0-ewDelA);
    double alpiMT  = alphas(mT)/M_PI;
    double ewDelRho = 3.0*GF*mT*mT/8/sqrt(2)/M_PI/M_PI*(1.0-2.0/3.0*(M_PI*M_PI/3+1.0)*alpiMT);
    double ewRho = 1.0/(1-ewDelRho);
}
