#ifndef SETTINGS_HH
#define SETTINGS_HH

#include <string>
#include <vector>
#include <cstdlib>
#include <fstream>
#include <iostream>

#include "ResBos/ConfigParser.hh"

namespace IO {

    class Settings {
        public:
            Settings(std::vector<std::string> fNames);
            template<typename SettingsType> SettingsType GetSetting(std::string key) const {
                if(cfgProcess->KeyExisits(key)) return cfgProcess->GetValueOfKey<SettingsType>(key); 
                else if(cfgCuts->KeyExisits(key)) return cfgCuts->GetValueOfKey<SettingsType>(key);
                else if(cfgModel->KeyExisits(key)) return cfgModel->GetValueOfKey<SettingsType>(key);
                else if(std::find(mandatorySettings.begin(), mandatorySettings.end(), key) != mandatorySettings.end()) return defaultSettings.find(key)->second;
                else throw std::runtime_error("Settings: Mandatory option for " + key + " does not exist. Please check your configuration files!");
            };
            bool KeyExisits(const std::string &key) const {
                if(cfgProcess->KeyExisits(key)) return true; 
                else if(cfgCuts->KeyExisits(key)) return true;
                else if(cfgModel->KeyExisits(key)) return true;
                else false;
            };
        private:
            std::vector<std::string> mandatorySettings;
            std::map<std::string, double, ciLess> defaultSettings; 
            void SetDefaults();
            void SetMandatory();
            std::string fName;
            ConfigParser *cfgProcess;
            ConfigParser *cfgCuts;
            ConfigParser *cfgModel;
    };

    template<> std::string Settings::GetSetting(std::string key) const;

}

#endif
