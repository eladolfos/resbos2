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
            // Constructors and Destructors
            Settings() {
                cfgProcess = new ConfigParser();
                cfgCuts = new ConfigParser();
                cfgModel = new ConfigParser();
            }
            Settings(std::vector<std::string> fNames);
            virtual ~Settings();

            // Get Settings
            template<typename SettingsType> 
            SettingsType GetSetting(const std::string& key) const {
                if(cfgProcess->KeyExists(key)) return cfgProcess->GetValueOfKey<SettingsType>(key); 
                else if(cfgCuts->KeyExists(key)) return cfgCuts->GetValueOfKey<SettingsType>(key);
                else if(cfgModel->KeyExists(key)) return cfgModel->GetValueOfKey<SettingsType>(key);
                else if(std::find(mandatorySettings.begin(), mandatorySettings.end(), key) != mandatorySettings.end()) return defaultSettings.find(key)->second;
                else throw std::runtime_error("Settings: Mandatory option for " + key + " does not exist. Please check your configuration files!");
            }

            virtual std::string GetSettingString(const std::string& key) const;

            virtual double GetSettingDouble(const std::string& key) const {
                return GetSetting<double>(key);
            }

            virtual int GetSettingInt(const std::string& key) const {
                return GetSetting<int>(key);
            }

            virtual bool GetSettingBool(const std::string& key) const;

            // Ensure the setting exists
            bool KeyExists(const std::string &key) const {
                if(cfgProcess->KeyExists(key)) return true; 
                else if(cfgCuts->KeyExists(key)) return true;
                else if(cfgModel->KeyExists(key)) return true;
                else return false;
            }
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

    template<> 
    std::string Settings::GetSetting(const std::string& key) const;

}

#endif
