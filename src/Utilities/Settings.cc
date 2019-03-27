#include "ResBos/Settings.hh"

namespace IO {

    Settings::Settings(std::vector<std::string> fNames){
        if(fNames.size() != 3) throw std::runtime_error("Settings: Invalid number of config files");
        cfgProcess = new ConfigParser(fNames[0]);     
        cfgCuts = new ConfigParser(fNames[1]);     
        cfgModel = new ConfigParser(fNames[2]);     
        SetMandatory();
        SetDefaults();
    }

    Settings::~Settings() {
        delete cfgProcess;
        delete cfgCuts;
        delete cfgModel;
    }

    //TODO: adjust this and update this function
    void Settings::SetMandatory() {
        mandatorySettings.push_back("AOrder");
        mandatorySettings.push_back("BOrder");
        mandatorySettings.push_back("COrder");
        mandatorySettings.push_back("HOrder");
        mandatorySettings.push_back("Process");
        mandatorySettings.push_back("PDF");
        mandatorySettings.push_back("iNonPert");
    }

    void Settings::SetDefaults() {
        //Default Settings
        defaultSettings["EWMassScheme"] = "OnShell";
        defaultSettings["beam"] = "pp"; 
        defaultSettings["ECM"] = "13000"; 
        defaultSettings["bMax"] = "1.5"; 
        defaultSettings["Q0"] = "1.5"; 
        defaultSettings["CFlags"] = "1";
        defaultSettings["ngag"] = "1";
        defaultSettings["mz"] = "91.18";
        defaultSettings["mw"] = "80.48";
        defaultSettings["mh"] = "125";
        defaultSettings["mt"] = "172";
        defaultSettings["mb"] = "4.75";
        defaultSettings["mc"] = "1.3";
        defaultSettings["ms"] = "0";
        defaultSettings["md"] = "0";
        defaultSettings["mu"] = "0";
    }

    void Settings::AddSetting(std::string name, std::string value) {
        defaultSettings[name] = value;
    }

    template<> 
    std::string Settings::GetSetting(const std::string& key) const {
        if(cfgProcess->KeyExists(key)) return cfgProcess->GetValueOfKey<std::string>(key); 
        else if(cfgCuts->KeyExists(key)) return cfgCuts->GetValueOfKey<std::string>(key);
        else if(cfgModel->KeyExists(key)) return cfgModel->GetValueOfKey<std::string>(key);
        else if(std::find(mandatorySettings.begin(), mandatorySettings.end(), key) == mandatorySettings.end()) 
            return defaultSettings.find(key)->second;
        else throw std::runtime_error("Settings: Option for " + key + " does not exist. Please check your configuration files!");
    }

    template<> 
    bool Settings::GetSetting(const std::string& key) const {
        std::string tmp = GetSetting<std::string>(key);
        std::transform(tmp.begin(), tmp.end(), tmp.begin(), ::tolower);
        if(tmp == "true") return true;
        else if(tmp == "false") return false;
        else throw std::runtime_error("Settings:: Option " + key + " is supposed to be true or false. Please check your configuration files!");
    }


    std::string Settings::GetSettingString(const std::string& key) const {
        return GetSetting<std::string>(key);
    }

    bool Settings::GetSettingBool(const std::string& key) const {
        return GetSetting<bool>(key);
    }

}
