#include "Settings.hh"

Settings::Settings(std::vector<std::string> fNames){
    if(fNames.size() != 3) throw std::runtime_error("Settings: Invalid number of config files");
    cfgProcess = new ConfigParser(fNames[0]);     
    cfgCuts = new ConfigParser(fNames[1]);     
    cfgModel = new ConfigParser(fNames[2]);     
}

template<typename SettingsType> SettingsType Settings::GetSetting(std::string key) const {
    if(cfgProcess->KeyExisits(key)) return cfgProcess->GetValueOfKey<SettingsType>(key); 
    else if(cfgCuts->KeyExisits(key)) return cfgCuts->GetValueOfKey<SettingsType>(key);
    else if(cfgModel->KeyExisits(key)) return cfgModel->GetValueOfKey<SettingsType>(key);
    else if(mandatorySettings.find(key) != mandatorySettings.end() && !mandatorySettings.find(key)->second) return defaultSettings.find(key)->second;
    else throw std::runtime_error("Settings: Mandatory option for " + key + " does not exist. Please check your configuration files!");
}

void Settings::SetDefaults() {

}
