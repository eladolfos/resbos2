#include "Settings.hh"

// Function to initialize the settings class, and read in from the different settings files
Settings::Settings(std::vector<std::string> fNames){
    if(fNames.size() != 3) throw std::runtime_error("Settings: Invalid number of config files");
    cfgProcess = new ConfigParser(fNames[0]);     
    cfgCuts = new ConfigParser(fNames[1]);     
    cfgModel = new ConfigParser(fNames[2]);     
    SetMandatory();
    SetDefaults();
}

// List of required settings
void Settings::SetMandatory() {
    mandatorySettings.push_back("AOrder");
    mandatorySettings.push_back("BOrder");
    mandatorySettings.push_back("COrder");
    mandatorySettings.push_back("HOrder");
    mandatorySettings.push_back("Process");
    mandatorySettings.push_back("PDF");
    mandatorySettings.push_back("iNonPert");
}

// List of Default settings
void Settings::SetDefaults() {
    //Default Settings (only need those that should not be defaulted to 0)
    defaultSettings.insert(std::make_pair<std::string, double>("beam",1)); 
    defaultSettings.insert(std::make_pair<std::string, double>("ECM",13000)); 
    defaultSettings.insert(std::make_pair<std::string, double>("bMax",1.5)); 
    defaultSettings.insert(std::make_pair<std::string, double>("Q0",1.5)); 
    defaultSettings.insert(std::make_pair<std::string, double>("CFlags",1));
    defaultSettings.insert(std::make_pair<std::string, double>("ngag",1));
    defaultSettings.insert(std::make_pair<std::string, double>("mz",91.18));
    defaultSettings.insert(std::make_pair<std::string, double>("mw",80.48));
    defaultSettings.insert(std::make_pair<std::string, double>("mh",125));
    defaultSettings.insert(std::make_pair<std::string, double>("mt",172));
    defaultSettings.insert(std::make_pair<std::string, double>("mb",4.75));
    defaultSettings.insert(std::make_pair<std::string, double>("mc",1.3));
}

// Function to get a given function, specialized template to allow strings to be returned
template<> std::string Settings::GetSetting(std::string key) const {
    if(cfgProcess->KeyExisits(key)) return cfgProcess->GetValueOfKey<std::string>(key); 
    else if(cfgCuts->KeyExisits(key)) return cfgCuts->GetValueOfKey<std::string>(key);
    else if(cfgModel->KeyExisits(key)) return cfgModel->GetValueOfKey<std::string>(key);
    else if(std::find(mandatorySettings.begin(), mandatorySettings.end(), key) != mandatorySettings.end()) 
        return Convert::TtoString(defaultSettings.find(key)->second);
    else throw std::runtime_error("Settings: Mandatory option for " + key + " does not exist. Please check your configuration files!");
}

