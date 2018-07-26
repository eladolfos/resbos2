#include "ResBos/ResBos.hh"
#include "ResBos/Process.hh"
#include "ResBos/Settings.hh"
#include "ResBos/Enums.hh"
#include "ResBos/Electroweak.hh"
#include "ResBos/QCDConst.hh"
#include "ResBos/PhaseSpace.hh"
#include "ResBos/Beam.hh"

namespace Process {

Process::~Process() {
    delete ps;
    delete ew;
}

void Process::Initialize(ResBos::ResBos* resbos_, const IO::Settings &s) {
    resbos = resbos_;
    ew = new Electroweak(&s);
}



}
