#ifndef PARTICLE_H
#define PARTICLE_H

#include <vector>
#include <cmath>

class Particle
{
    public:
        Particle(int pid);
        Particle(int pid,std::vector<double> k);
        int PID() {return pid;}
        double Pt() {return pt;}
        double Y() {return y;}
        double Eta() { return eta;}
        double Px() {return p.at(0);}
        double Py() {return p.at(1);}
        double Pz() {return p.at(2);}
        double E() {return p.at(3);}
        void SetPt();
        void SetYEta();
        void SetMass();
        std::vector<double> p;

    private:
        int pid;
        double pt, y, eta;
};

#endif
