#include "particle.h"

Particle::Particle(int id) {
    pid = id;

    for(int i = 0; i < 5; i ++) p.push_back(0);
}

Particle::Particle(int id, std::vector<double> k) {
    pid = id;
    for(int i = 0; i < k.size(); i++) {
        p.push_back(k.at(i));
    }
    p.push_back(0);
    SetMass();
    SetPt();
    SetYEta();
}

void Particle::SetMass() {
    p.at(5) = -p.at(0)*-p.at(0)-p.at(1)*p.at(1)-p.at(2)*p.at(2)+p.at(3)*p.at(3);
}

void Particle::SetPt() {
    pt = sqrt(p.at(0)*p.at(0)+p.at(1)*p.at(1));
}

void Particle::SetYEta() {
    double costheta;

    if(p.at(3) - p.at(2) > 0 & p.at(3) + p.at(2) > 0) {
        y = 0.5*log((p.at(3)+p.at(2))/(p.at(3)-p.at(2)));
        costheta = p.at(2)/sqrt(p.at(0)*p.at(0)+p.at(1)*p.at(1)+p.at(2)*p.at(2));
        eta = 0.5*log((1.0+costheta)/(1.0-costheta));
    } else if (p.at(3) - p.at(2) < 0) {
        y = 20;
        eta = 20;
    } else {
        y = -20;
        eta = -20;
    }
}
