#include "ResBos/Electroweak.hh"
#include "ResBos/Settings.hh"

Electroweak::Electroweak(const IO::Settings &s){ 
    // Setup how the vector boson masses are to be handled
    std::string schemeStr = s.GetSetting<std::string>("EWMassScheme");
    if(schemeStr.compare("OnShell") == 0) massScheme = EWMassScheme::OnShell;
    else if(schemeStr.compare("PoleScheme") == 0) massScheme = EWMassScheme::PoleScheme;
    else if(schemeStr.compare("ComplexMass") == 0) massScheme = EWMassScheme::ComplexMass;
    else throw std::runtime_error("Electroweak: Invalid mass scheme choice. Check manual for valid options.");

    // Setup what the EW input parameters
//    bool flagGF = s.KeyExisits("GF");
//    bool flagA0 = s.KeyExisits("alpha0");
//    bool flagAMZ = s.KeyExisits("alphaMz");
//    bool flagMZ = s.KeyExisits("Mz");
//    bool flagMW = s.KeyExisits("Mw");
//    bool flagSW = s.KeyExisits("sw");
//    std::cout << flagGF << flagA0 << flagAMZ << flagMZ << flagMW << flagSW << std::endl;
//    if(flagGF && flagMW && flagMZ) {inputs=EWInputs::GFMWMZ; std::cout << "1" << std::endl;}
//    else if(flagA0 && flagMW && flagMZ) {inputs=EWInputs::AMWMZ;  std::cout << "2" << std::endl;}
//    else if(flagA0 && flagSW && flagMZ) {inputs=EWInputs::ASWMZ;  std::cout << "3" << std::endl;}
//    else if(flagA0 && flagSW && flagGF) {inputs=EWInputs::ASWGF;  std::cout << "4" << std::endl;}
//    else if(flagA0 && flagGF && flagMZ) {inputs=EWInputs::AGFMZ;  std::cout << "5" << std::endl;}

//    fixedAlpha = s.GetSetting<bool>("FixedAlpha");

    inputs = EWInputs::GFMWMZ;
    switch(inputs) {
        case(EWInputs::GFMWMZ):
            GF = s.GetSetting<double>("GF");
            mW = s.GetSetting<double>("Mw");
            mZ = s.GetSetting<double>("Mz");
            gamW = s.GetSetting<double>("gamW");
            gamZ = s.GetSetting<double>("gamZ");
            break;
        case(EWInputs::AMWMZ):
            alpha0 = s.GetSetting<double>("alpha0");
            mW = s.GetSetting<double>("Mw");
            mZ = s.GetSetting<double>("Mz");
            gamW = s.GetSetting<double>("gamW");
            gamZ = s.GetSetting<double>("gamZ");
            break;
        case(EWInputs::ASWMZ):
            alpha0 = s.GetSetting<double>("alpha0");
            sw = s.GetSetting<double>("sw");
            mZ = s.GetSetting<double>("Mz");
            gamZ = s.GetSetting<double>("gamZ");
            break;
        case(EWInputs::ASWGF):
            alpha0 = s.GetSetting<double>("alpha0");
            sw = s.GetSetting<double>("sw");
            GF = s.GetSetting<double>("GF");
            break;
        case(EWInputs::AGFMZ):
            alpha0 = s.GetSetting<double>("alpha0");
            GF = s.GetSetting<double>("GF");
            mZ = s.GetSetting<double>("Mz");
            gamZ = s.GetSetting<double>("gamZ");
            break;
    }

    mT = s.GetSetting<double>("mT");
    mH = s.GetSetting<double>("mH");
    gamT = s.GetSetting<double>("gamT");
    gamH = s.GetSetting<double>("gamH");

    if(massScheme==EWMassScheme::ComplexMass) {
        mZ.imag(gamZ);
        mW.imag(gamW);
        mH.imag(gamH);
        mT.imag(gamT);
    }

    CalculateParams();
}

void Electroweak::CalculateParams() {
    if(inputs != EWInputs::GFMWMZ) 
        throw std::runtime_error("Electroweak: Currently those inputs are not implemented!");
    
    if(massScheme==EWMassScheme::PoleScheme) 
        throw std::runtime_error("Electroweak: Currently the Pole Mass Scheme is not implemented!");

    std::complex<double> cws = mW*mW/mZ/mZ;
    std::complex<double> sws = static_cast<std::complex<double>>(1) - cws;
    alpha0 = sqrt(2.0)*mW*mW*GF*sws/M_PI;
    acoupl = 2.0*M_PI*alpha0;
    zcoupl = M_PI*alpha0/sws/cws;
    wcoupl = sqrt(2.0)*mW*mW*GF/2.0;
}
