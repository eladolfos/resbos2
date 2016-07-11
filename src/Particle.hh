#ifndef PARTICLE_H
#define PARTICLE_H

#include <vector>
#include <cmath>
#include "TLorentzVector.h"

class Particle : public TObject {
    public:
        Particle();
        Particle(int pid);
        Particle(int id, double Px, double Py, double Pz, double E, double M=0);

        // Only for final state particle decays in the cases of:
        //      - H -> ZZ
        //      - H -> WW
        //      - H -> ZA
        //      - W -> tb
        void SetDecay(bool decayMode) {decay = decayMode;}

        inline int PID() {return pid;}
        inline double Pt() {return p.Pt();}
        inline double Y() {return p.Rapidity();}
        inline double Eta() {return p.Eta();}
        inline double Px() {return p.Px();}
        inline double Py() {return p.Py();}
        inline double Pz() {return p.Pz();}
        inline double E() {return p.E();}
        inline double M() {return p.M();}

    private:
        int pid;
        TLorentzVector p;
        bool decay;

    ClassDef(Particle,1);
};

#endif
