#include "Particle.hh"

// Needed to get ROOT to understand how to store the information
ClassImp(Particle); 

// Initialization of particle class
Particle::Particle() {
    pid = 0;
    decay = false;
    p.SetPxPyPzE(0,0,0,0);
}

// Initialization of particle class
Particle::Particle(int id) {
    pid = id;
    decay = false;
}

// Initialization of particle class
Particle::Particle(int id, double Px, double Py, double Pz, double E, double M) {
    double eps = 1E-8;
    pid = id;

    p.SetPxPyPzE(Px,Py,Pz,E);
    // Ensure that the momentum is valid based on the input mass
    if(std::abs(p.M()-M)/M > eps) std::runtime_error("Particle: Mass of particle is not consistent");
    decay = false;
}

// Set momentum of the particle
void Particle::SetMomentum(double Px, double Py, double Pz, double E, double M) {
    double eps = 1E-8;

    p.SetPxPyPzE(Px,Py,Pz,E);
    // Ensure that the momentum is valid based on the input mass
    if(std::abs(p.M()-M)/M > eps) std::runtime_error("Particle: Mass of particle is not consistent");
}
