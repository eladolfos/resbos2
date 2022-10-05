#include "ResBos/ResBos.hh"
#include "ResBos/Process.hh"
#include "ResBos/Settings.hh"
#include "ResBos/Enums.hh"
#include "ResBos/QCDConst.hh"
#include "ResBos/Beam.hh"

namespace ResBos {

Process::Process(std::shared_ptr<ResBos> resbos_, const IO::Settings &settings) : resbos(resbos_) {
    ew = std::unique_ptr<Electroweak>(new Electroweak(&settings));
    ps = nullptr;
}

Process::~Process() {}

double Process::NonPertY(double, const std::vector<double> &pert, const std::vector<double> &asym) const {
    return pert[0] - asym[0];
}

double Process::NonPertW(double, const std::array<double, 2>&, const std::vector<double> &resum) const {
    return resum[0];
}

std::array<double, 4> Process::CalcCorrection(double, const std::vector<double>&) const {
    return {1, 1, 1, 1};
}

}
