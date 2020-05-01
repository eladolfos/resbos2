#ifndef EXPERIMENT_HH
#define EXPERIMENT_HH

#include "ResBos/Beam.hh"
#include "ResBos/Calculation.hh"
#include "ResBos/Convolution.hh"
#include "ResBos/Enums.hh"
#include "ResBos/Grid3D.hh"
#include "ResBos/HoppetInterface.hh"
#include "ResBos/Process.hh"
#include "ResBos/Pdf.hh"
#include "ResBos/ResBos.hh"
#include "ResBos/Settings.hh"
#include "ResBos/Utility.hh"
#include "ResBos/Vegas.hh"

#include <algorithm>


enum class ExpType {Collider, ColliderShape, Fixed1, Fixed2};

namespace ResBos {
    class ResBos;
    class Process;
}

class Experiment {
    public:
        Experiment();
        Experiment(const ExpType&, const std::string&, const double&,
                   const std::vector<double>&, const int &id_ = 0, const double &yPz = 0);
        virtual ~Experiment() = default;
        double GetPrediction(const double&, const double&, const double&, const double&);
        void SetGees(std::vector<double> g) { resbos -> GetCalculation() -> SetNonPertCoefficients(g); }

    private:
        ExpType experiment;
        std::shared_ptr<ResBos::ResBos> resbos;
        std::unique_ptr<ResBos::Calculation> asym, pert;
        std::map<std::pair<double,double>,double> yResults;
        int id;
        double yPz;

};

#endif
