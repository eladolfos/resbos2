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

namespace YAML {
template<typename T>
struct convert;
}

enum class ExpType {Collider, ColliderRapidity, ColliderRapidity1, ColliderRapidity2, ColliderRapidity3, ColliderRapidity4, ColliderRapidity5, ColliderRapidity6, ColliderShape, Fixed1, Fixed2};

namespace ResBos {
    class ResBos;
    class Process;
}

class Experiment {
    public:
        Experiment();
        Experiment(const ExpType&, const std::string&, const double&,
                   const size_t &id_ = 0, const double &yPz = 0);
        Experiment(const Experiment &other) {
            fit = other.fit;
            calculate = other.calculate;
            experiment = other.experiment;
            name = other.name;
            beam = other.beam;
            ecm = other.ecm;
            resbos = other.resbos;
            yResults = other.yResults;
            id = other.id;
            yPz = other.yPz;
            yk = other.yk;
            QMean = other.QMean;
            yMean = other.yMean;
            norm = other.norm;
        }
        Experiment &operator=(const Experiment &other) {
            fit = other.fit;
            calculate = other.calculate;
            experiment = other.experiment;
            name = other.name;
            beam = other.beam;
            ecm = other.ecm;
            resbos = other.resbos;
            yResults = other.yResults;
            id = other.id;
            yPz = other.yPz;
            yk = other.yk;
            QMean = other.QMean;
            yMean = other.yMean;
            norm = other.norm;

            return *this;
        }
        void Init();
        void SetNorm(double _norm) { norm = _norm; }
        double Norm() const { return norm; }
        size_t Id() const { return id; }
        bool ToFit() const { return fit; }
        std::string Name() const { return name; }
        virtual ~Experiment() = default;
        double GetPrediction(const double&, const double&, const double&, const double&, bool=false);
        void SetGees(std::vector<double> g) { 
            resbos -> GetCalculation() -> SetNonPertCoefficients(g); 
        }
        void ClearCache() {
            // std::map<std::pair<double, double>, double>().swap(QMean);
            // std::map<std::pair<double, double>, double>().swap(yMean);
            resbos -> GetCalculation() -> ClearMap();
        }

        friend struct YAML::convert<Experiment>;

        bool calculate{};
    private:
        bool fit{}, yk{};
        ExpType experiment;
        std::string name, beam;
        double ecm;
        std::shared_ptr<ResBos::ResBos> resbos;
        std::unique_ptr<ResBos::Calculation> asym, pert;
        std::map<std::pair<double,double>,double> yResults;
        size_t id;
        double yPz;
        double norm{};
        std::map<std::pair<double,double>,double> QMean{}, yMean{};
};

#endif
