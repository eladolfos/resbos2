#include "Particle.hh"
#include <stdexcept>

ClassImp(Particle); 

Particle::Particle() {
    pid = 0;
    decay = false;
    p.SetPxPyPzE(0,0,0,0);
}

Particle::Particle(int id) {
    pid = id;
    decay = false;
}

Particle::Particle(int id, double Px, double Py, double Pz, double E, double M) {
    double eps = 1E-8;
    pid = id;

    p.SetPxPyPzE(Px,Py,Pz,E);
    if(std::abs(p.M()-M)/M > eps) std::runtime_error("Particle: Mass of particle is not consistent");
    decay = false;
}

void Particle::SetMomentum(double Px, double Py, double Pz, double E, double M) {
    double eps = 1E-8;

    p.SetPxPyPzE(Px,Py,Pz,E);
    if(std::abs(p.M()-M)/M > eps) std::runtime_error("Particle: Mass of particle is not consistent");
}
