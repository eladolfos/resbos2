#ifndef SETTINGS_HH
#define SETTINGS_HH

#include <string>
#include <vector>
#include <cstdlib>
#include <fstream>
#include <iostream>

#include "Log.hh"
#include "ConfigParser.hh"

class Settings {
    public:
        Settings(std::vector<std::string> fNames);
        template<typename SettingsType> SettingsType GetSetting(std::string key) const;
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

#endif
