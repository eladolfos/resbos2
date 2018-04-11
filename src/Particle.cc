#include "ResBos/Particle.hh"

bool Particle::isFinal() const {
    if(status == 1) return true;
    return false;
}
