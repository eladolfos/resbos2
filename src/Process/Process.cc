#include "ResBos/ResBos.hh"
#include "ResBos/Process.hh"
#include "ResBos/Settings.hh"
#include "ResBos/Enums.hh"
#include "ResBos/Electroweak.hh"
#include "ResBos/QCDConst.hh"
#include "ResBos/PhaseSpace.hh"
#include "ResBos/Beam.hh"

namespace ResBos {

Process::Process(ResBos* resbos_, const IO::Settings &settings) : resbos(resbos_) {
    ew = new Electroweak(&settings);
    ps = nullptr;
}

Process::~Process() {
    delete ps;
    delete ew;
}

}
