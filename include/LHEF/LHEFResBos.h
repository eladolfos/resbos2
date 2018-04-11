#ifndef LHAUP_H
#define LHAUP_H

/*********************************************************************
 * A set of classes to implement the LHEF3 file format.
 * Based off of the implementation found in Pythia8
 ********************************************************************/

#include "LHEF/LHEF3.h"

class Event;

class LHEF3FromResBos {
    public:
        bool OpenLHEF(std::string);
        bool SetInit(const Event&);
        bool SetEvent(const Event&);
        bool CloseLHEF(bool);

    private:
        // LHEF3 writer
        LHEF::Writer writer;

        // Number of digits to set width of double write out
        int pDigits;
        bool writeToFile;

        // Some internal init and event block objects for convenience
        LHEF::HEPRUP heprup;
        LHEF::HEPEUP hepeup;
};


#endif
