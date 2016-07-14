#include "ConfigParser.hh"

template <> std::string Convert::StringtoT<std::string>(std::string const &val) {
    return val;
};

ConfigParser::ConfigParser(const std::string &fName) {
    this -> fName = fName;
    ExtractKeys();
}

bool ConfigParser::KeyExisits(const std::string &key) const {
    return contents.find(key) != contents.end();
}

template <typename ValueType> ValueType ConfigParser::GetValueOfKey(const std::string &key, ValueType const &defaultValue) const {
    if(!KeyExisits(key)) return defaultValue;

    return Convert::StringtoT<ValueType>(contents.find(key)->second);
}

bool ConfigParser::ValidLine(const std::string &line) const {
    std::string temp = line;
    temp.erase(0, temp.find_first_not_of("\t "));
    if(temp[0] == '=') return false;

    for(size_t i = temp.find('=') + 1; i < temp.length(); i++) {
        if(temp[i] != ' ') return true;
    }

    return false;
}

void ConfigParser::ExtractKey(std::string &key, size_t const &sepPos, const std::string &line) const {
    key = line.substr(0, sepPos);
    if(key.find('\t') != line.npos || key.find(' ') != line.npos) key.erase(key.find_first_of("\t "));
}

void ConfigParser::ExtractValue(std::string &value, size_t const &sepPos, const std::string &line) const {
    value = line.substr(sepPos +1);
    value.erase(0,value.find_first_not_of("\t "));
    value.erase(value.find_last_not_of("\t ") + 1);
}

void ConfigParser::ExtractContents(const std::string &line) {
    std::string temp = line;
    temp.erase(0, temp.find_first_not_of("\t "));
    size_t sepPos = temp.find('=');

    std::string key, value;
    ExtractKey(key, sepPos, temp);
    ExtractValue(value, sepPos, temp);

    if(!KeyExisits(key))
        contents.insert(std::pair<std::string, std::string>(key, value));
    else
        throw std::runtime_error("ConfigParser: Repeated options in " + fName + ". Please check!");
}

void ConfigParser::ParseLine(const std::string &line, size_t const lineNo) {
    if(line.find('=') == line.npos)
        throw std::runtime_error("ConfigParser: Couldn't find separator on line: " + Convert::TtoString(lineNo));

    if(!ValidLine(line))
        throw std::runtime_error("ConfigParser: Bad format for line: " + Convert::TtoString(lineNo));

    ExtractContents(line);
}

void ConfigParser::ExtractKeys() {
    std::ifstream file;
    file.open(fName.c_str());
    if(!file) throw std::runtime_error("ConfigParser: File " + fName + " couldn't be opened. Check to make sure it exists");

    std::string line;
    size_t lineNo = 0;
    while(std::getline(file, line)) {
        lineNo++;
        std::string temp = line;

        if(temp.empty()) continue;

        RemoveComment(temp);
        if(OnlyWhitespace(temp)) continue;

        ParseLine(temp, lineNo);
    }

    file.close();
}
