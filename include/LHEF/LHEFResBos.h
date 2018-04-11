#ifndef LHAUP_H
#define LHAUP_H

/*********************************************************************
 * A set of classes to implement the LHEF3 file format.
 * Based off of the implementation found in Pythia8
 ********************************************************************/

#include "LHEF/LHEF3.h"

class LHEF3FromResBos {
    public:
        bool OpenLHEF(std::string);
        bool SetInit();
        bool SetEvent(int);
        bool CloseLHEF(bool);

    private:
        LHEF::Writer writer;
};


#endif
