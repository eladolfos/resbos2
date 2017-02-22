#ifndef PARTICLE_H
#define PARTICLE_H

#include <vector>
#include <cmath>
#include "TLorentzVector.h"

// Class to store all the information needed for the particles in the root file
class Particle : public TObject {
    private:
        int pid;
        TLorentzVector p;
        bool decay;

    public:
        Particle();
        Particle(int pid);
        Particle(int id, double Px, double Py, double Pz, double E, double M=0);
        Particle(int id, TLorentzVector pIn) : pid(id), p(pIn) {};

        // Only for final state particle decays in the cases of:
        //      - H -> ZZ
        //      - H -> WW
        //      - H -> ZA
        //      - W -> tb
        inline void SetDecay(bool decayMode) {decay = decayMode;}
        void SetMomentum(double Px, double Py, double Pz, double E, double M=0);
        inline void SetPID(int id) { pid = id; };

        inline int PID() {return pid;}
        inline double Pt() {return p.Pt();}
        inline double Y() {return p.Rapidity();}
        inline double Eta() {return p.Eta();}
        inline double Px() {return p.Px();}
        inline double Py() {return p.Py();}
        inline double Pz() {return p.Pz();}
        inline double E() {return p.E();}
        inline double M() {return p.M();}

        ClassDef(Particle,1);

};

#endif
