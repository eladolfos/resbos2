#include "ResBos/ResBos.hh"
#include "ResBos/Beam.hh"
#include "ResBos/Calculation.hh"
#include "ResBos/Process.hh"
#include "ResBos/Settings.hh"


namespace ResBos {

ResBos::ResBos() {}

ResBos::~ResBos{
    delete settings;
    delete process;
    delete calc;
}

std::function<double(double*, double)> ResBos::GetXSect() {}

}
