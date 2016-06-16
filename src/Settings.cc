#include "Settings.hh"

Settings::Settings(std::ifstream &infile, LOGGER::teestream &out){
    std::string line;
    out << " Read from input file ------------------------------------------- " << std::endl;
    while(std::getline(infile,line)) {
        out << line << std::endl;
    }
    out << " ---------------------------------------------------------------- " << std::endl;
    return;
}

void Settings::SetDefaults() {

}

void Settings::SetGrid(std::string line, int type){
    switch(type){
        case 1: 
            QGrid = line; 
            break;
        case 2:
            QtGrid = line;
            break;
        case 3:
            YGrid = line;
            break;
        case 4:
            Y2Grid = line;
            break;
    }
}

void Settings::SetMass(std::string line, int PID) {
    double mass = atof(line.c_str());
    switch(PID) {
        case 1:
            md = mass;
            break;
        case 2:
            mu = mass;
            break;
        case 3:
            ms = mass;
            break;
        case 4:
            mc = mass;
            break;
        case 5:
            mb = mass;
            break;
        case 6:
            mt = mass;
            break;
        case 22:
            ma = mass;
            break;
        case 23:
            mz = mass;
            break;
        case 24:
            mw = mass;
            break;
        case 25:
            mh = mass;
            break;
    }
}

double Settings::GetM(int PID) {
    switch(PID) {
        case 1:
            return md;
        case 2:
            return mu;
        case 3:
            return ms;
        case 4:
            return mc;
        case 5:
            return mb;
    }
}

void Settings::SetG(std::string line, int type){
    double gIn = atof(line.c_str());
    switch(type) {
        case 1:
            g[0] = gIn;
            break;
        case 2:
            g[1] = gIn;
            break;
        case 3:
            g[2] = gIn;
            break;
    }
}

void Settings::SetMin(std::string line, int type){
    int length = atoi(line.c_str());
    switch(type) {
        case 1:
            Q[0] = length;
            break;
        case 2:
            Qt[0] = length;
            break;
        case 3:
            Y[0] = length;
            break;
        case 4:
            Y2[0] = length;
            break;
    }
}

void Settings::SetMax(std::string line, int type){
    int length = atoi(line.c_str());
    switch(type) {
        case 1:
            Q[1] = length;
            break;
        case 2:
            Qt[1] = length;
            break;
        case 3:
            Y[1] = length;
            break;
        case 4:
            Y2[1] = length;
            break;
    }
}

void Settings::SetStep(std::string line, int type){
    int length = atoi(line.c_str());
    switch(type) {
        case 1:
            Q[2] = length;
            break;
        case 2:
            Qt[2] = length;
            break;
        case 3:
            Y[2] = length;
            break;
        case 4:
            Y2[2] = length;
            break;
    }
}
