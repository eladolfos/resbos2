#ifndef RESBOS_H
#define RESBOS_H

#include "grid.h"
#include "log.h"
#include "error.h"
#include "process.h"
#include "interpolate.h"
#include "lhapdf.h"
#include "settings.h"
#include "vegas.h"
#include "root.h"

inline void readinfile(std::ostream &out, std::string filename) {
    std::ifstream infile;
    infile.open(filename.c_str());
    std::string line;

    if(infile.is_open()){
        out << " Read from input file ------------------------------------------- " << std::endl;
        while(std::getline(infile, line)) {
            out << line << std::endl;
        }
        infile.close();
        out << " ---------------------------------------------------------------- " << std::endl;
    } else {
        error(" File cannot be opened, check to make sure " + filename + " exists.", 3);
    }

    return;
}


#endif
