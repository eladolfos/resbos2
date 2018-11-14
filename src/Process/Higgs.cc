#include <cmath>

#include "ResBos/Beam.hh"
#include "ResBos/Electroweak.hh"
#include "ResBos/PhaseSpace.hh"
#include "ResBos/Process/DrellYan.hh"
#include "ResBos/QCDConst.hh"
#include "ResBos/ResBos.hh"
#include "ResBos/Settings.hh"

#ifdef DEBUG
#define LOGGING_LEVEL_1
#endif

#include "ResBos/Logger.hh"

namespace ResBos {

REGISTER(Higgs);
REGISTER(HiggsJet);

Higgs::Higgs(ResBos *resbos_, const IO::Settings &settings) : Process(resbos_, settings) {
    name = "Higgs";
};

// Process specific initialization
void DrellYan::Initialize(const IO::Settings &settings) {

