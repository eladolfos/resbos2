// ***************************************************************
// This file was created using the bat-project script.
// bat-project is part of Bayesian Analysis Toolkit (BAT).
// BAT can be downloaded from http://mpp.mpg.de/bat
// ***************************************************************

#include <BAT/BCGaussianPrior.h>
#include <BAT/BCMath.h>
#include "NonPertFit/NonPertFit.hh"
#include "ResBos/Calculation.hh"
#include "ResBos/Convolution.hh"
#include "ResBos/Grid3D.hh"
#include "ResBos/Grid2D.hh"
#include "ResBos/HoppetInterface.hh"
#include "ResBos/Pdf.hh"
#include "ResBos/Process.hh"
#include "ResBos/PhaseSpace.hh"
#include "ResBos/ResBos.hh"
#include "ResBos/Settings.hh"
#include "ResBos/Utility.hh"
#include "fmt/format.h"

#include "TH2.h"

#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wshadow"
#include "yaml-cpp/yaml.h"
#pragma GCC diagnostic pop

#include <iostream>

double pyalem(double q2){
// Returns the running electromagnetic coupling alpha
//PN Stolen shamelessly from ResBos
//
//...Calculate real part of photon vacuum polarization.
//...For leptons simplify by using asymptotic (q^2 >> m^2) expressions.
//   For hadrons use parametrization of H. Burkhardt et al.
//   See R. Kleiss et al, CERN 89-08, vol. 3, pp. 129-131.
//csb___see also Phys.Lett.B356:398-403,1995

  double pi, alpha0, rpigg, aempi;
  pi = 3.141592654;
  alpha0=1./137.04;
  aempi= alpha0/(3.*pi);

  if (q2 < 2e-6)
    rpigg =0.0;
  else if(q2 < 0.09)
    rpigg = aempi*(13.4916 + log(q2)) + 0.00835*log(1.+q2);
  else if(q2 < 9.)
    rpigg=aempi*(16.3200+2.0*log(q2))+ 0.00238*log(1.0+3.927*q2);
  else if(q2 < 1e4)
    rpigg=aempi*(13.4955+3.0*log(q2))+0.00165+ 0.00299*log(1.0+q2);
  else
    rpigg=aempi*(13.4955+3.0*log(q2))+ 0.00221 + 0.00293*log(1.0+q2);

//...Calculate running alpha_em.
  return alpha0/(1.0-rpigg);
}//pyalem ->

std::unique_ptr<IO::Settings> NonPertFit::global_settings = nullptr;

namespace YAML {
template<>
struct convert<Fitting::Parameter> {
    static Node encode(const Fitting::Parameter &param) {
        Node node;
        node.push_back(param.name);
        node.push_back(param.fixed_val);
        node.push_back(param.min_val);
        node.push_back(param.max_val);
        node.push_back(param.prior);
        node.push_back(param.prior_params);
        node.push_back(param.latexName);
        node.push_back(param.fixed);

        return node;
    }

    static bool decode(const Node &node, Fitting::Parameter &param) {
        if(!node.IsSequence() || node.size() != 8) return false;
        param.name = node[0].as<std::string>();
        param.fixed_val = node[1].as<double>();
        param.min_val = node[2].as<double>();
        param.max_val = node[3].as<double>();
        param.prior = node[4].as<std::string>();
        param.prior_params = node[5].as<std::vector<double>>();
        param.latexName = node[6].as<std::string>();
        param.fixed = !node[7].as<bool>();

        return true;
    }
};

template<>
struct convert<ExpType> {
    static Node encode(const ExpType &type) {
        Node node;
        switch(type) {
            case ExpType::Collider:
                node.push_back("collider");
                break;
            case ExpType::ColliderShape:
                node.push_back("collider shape");
                break;
            case ExpType::Fixed1:
                node.push_back("fixed1");
                break;
            case ExpType::Fixed2:
                node.push_back("fixed2");
                break;
            case ExpType::ColliderRapidity:
                node.push_back("collider rapidity");
                break;
            case ExpType::ColliderRapidity1:
                node.push_back("collider rapidity1");
                break;
            case ExpType::ColliderRapidity2:
                node.push_back("collider rapidity2");
                break;
            case ExpType::ColliderRapidity3:
                node.push_back("collider rapidity3");
                break;
            case ExpType::ColliderRapidity4:
                node.push_back("collider rapidity4");
                break;
            case ExpType::ColliderRapidity5:
                node.push_back("collider rapidity5");
                break;
            case ExpType::ColliderRapidity6:
                node.push_back("collider rapidity6");
                break;
        }

        return node;
    }

    static bool decode(const Node &node, ExpType &type) {
        auto name = node.as<std::string>();
        if(name == "collider") type = ExpType::Collider;
        else if(name == "collider shape") type = ExpType::ColliderShape;
        else if(name == "fixed1") type = ExpType::Fixed1;
        else if(name == "fixed2") type = ExpType::Fixed2;
        else if(name == "collider rapidity") type = ExpType::ColliderRapidity;
        else if(name == "collider rapidity1") type = ExpType::ColliderRapidity1;
        else if(name == "collider rapidity2") type = ExpType::ColliderRapidity2;
        else if(name == "collider rapidity3") type = ExpType::ColliderRapidity3;
        else if(name == "collider rapidity4") type = ExpType::ColliderRapidity4;
        else if(name == "collider rapidity5") type = ExpType::ColliderRapidity5;
        else if(name == "collider rapidity6") type = ExpType::ColliderRapidity6;
        else throw std::runtime_error("Invalid Experiment type" + name + "\n");

        return true;
    }
};

template<>
struct convert<Experiment> {
    static Node encode(const Experiment &experiment) {
        Node node;
        node.push_back(experiment.id);
        node.push_back(experiment.name);
        node.push_back(experiment.experiment);
        node.push_back(experiment.norm);
        node.push_back(experiment.beam);
        node.push_back(experiment.ecm);
        node.push_back(experiment.yPz);
        node.push_back(experiment.yk);
        node.push_back(experiment.fit);
        node.push_back(experiment.calculate);

        return node;
    }

    static bool decode(const Node &node, Experiment &experiment) {
        if(!node.IsSequence() || node.size() != 10) return false;
        experiment.id = node[0].as<size_t>();
        experiment.name = node[1].as<std::string>();
        experiment.experiment = node[2].as<ExpType>();
        experiment.norm = node[3].as<double>();
        experiment.beam = node[4].as<std::string>();
        experiment.ecm = node[5].as<double>();
        experiment.yPz = node[6].as<double>();
        experiment.yk = node[7].as<bool>();
        experiment.fit = node[8].as<bool>();
        experiment.calculate = node[9].as<bool>();

        return true;
    }
};

}

void NonPertFit::ParseParameters() {
    YAML::Node paramYAML = YAML::LoadFile(global_settings -> GetSettingString("ParameterFile"));
    auto parameters = paramYAML["Parameters"];
    for(auto parameter : parameters) {
        params.emplace_back(parameter["parameter"].as<Fitting::Parameter>());
        auto param = params.back();
        if(!param.IsFixed()) {
            AddParameter(param.Name(), param.Min(), param.Max(), param.LatexName(), "");
            if(param.Prior() == "constant") GetParameters().Back().SetPriorConstant();
            else if(param.Prior() == "gaussian") {
                auto prior_params = param.PriorParams();
                GetParameters().Back().SetPrior(
                        new BCGaussianPrior(prior_params[0], prior_params[1]));
            } else throw std::runtime_error("Invalid prior " + param.Prior() + '\n');
        }
    }
}

// ---------------------------------------------------------
NonPertFit::NonPertFit(const std::string& name)
    : BCModel(name)
{

    ParseParameters();
    InitResBos();

    // Define observables here, too. For example:
    //AddObservable("qt_dist", 0, 100, "#mu^{2}", "[GeV^{2}]");

    count = 0;
}

// ---------------------------------------------------------
NonPertFit::~NonPertFit()
{
}

std::map<std::string, double> NonPertFit::Parameters(const std::vector<double> &pars) const {
    size_t idx = 0;
    std::map<std::string, double> result;
    for(const auto &param : params) {
        if(param.IsFixed()) result[param.Name()] = param.Value();
        else result[param.Name()] = pars[idx++];
    }

    return result;
}

// ---------------------------------------------------------
double NonPertFit::LogLikelihood(const std::vector<double>& pars)
{
    static bool first = true;
    std::map<std::string, double> m_pars = Parameters(pars);

    // return the log of the conditional probability p(data|pars).
    // This is where you define your model.
    // BCMath contains many functions you will find helpful.
    size_t nParams = global_settings -> GetSetting<std::size_t>("NParams");
    std::vector<double> g;
    for(size_t iParam = 0; iParam < nParams; ++iParam) {
        g.push_back(m_pars[fmt::format("g{}", iParam+1)]);
    }
    if(g[2] < g[3]) return -1e99;

    if(std::abs(g[2])*2*pow(1e6, 0.2) > g[0] && g[2] < 0
            && global_settings -> GetSettingString("NonPert") == "SIYYgy")
        return -1e99;

    if(first) {
        BCLog::Out(BCLog::LogLevel::detail,
            "Calculating First Iteration:");
        BCLog::Out(BCLog::LogLevel::detail,
            "============================");
    }


    double logl = 0;
    double prediction = 0;
    size_t lastType = 0;
    bool reset = false;
    for(auto experiment : experiments) {
        experiment.second -> SetGees(g);
        if((count % global_settings -> GetSetting<size_t>("AvgUpdateRate") == 0) 
            && count < 5000) {
            reset = true;
            // experiment.second -> ClearCache();
        }
    }
//#pragma omp parallel for
    size_t last_type = 0;
    for(unsigned int i = 0; i < GetNDataPoints(); ++i) {
        // get data point
        std::vector<double>& x = GetDataSet()->GetDataPoint(i).GetValues();

        size_t type = static_cast<size_t>(x[0]);
        double Qmin = x[1];
        double Qmax = x[2];
        double pT = x[3];

        if(experiments.find(type) == experiments.end()) continue;
        else if(experiments[type] -> ToFit()) {
            try {
                prediction = x[12] * experiments[type] -> GetPrediction(Qmin, Qmax, pT, x[11], reset);
            } catch(std::runtime_error&) {
                return -1e99;
            }
        } else continue;

        double norm = m_pars[experiments[type] -> Name()];
        if(experiments[type] -> Name() == "ATLASy1" || experiments[type] -> Name() == "ATLASy2" || experiments[type] -> Name() == "ATLASy3" ||
           experiments[type] -> Name() == "ATLASy4" || experiments[type] -> Name() == "ATLASy5" || experiments[type] -> Name() == "ATLASy6") norm = m_pars["ATLASy1"];
        // prediction *= norm;

        if(std::isnan(prediction)) return -1e99;

//#pragma omp critical
        double norm_std = experiments[type] -> Norm();
        double residue = (x[4] - prediction - norm*norm_std)/(x[5]);
        double chi2 = residue*residue;
        if(type != last_type) {
            chi2 += norm*norm;
            last_type = type;
        }
        // logl += BCMath::LogGaus(prediction,x[4],x[5]);
        logl += chi2;
        if(first) {
            if(lastType != type) {
                BCLog::Out(BCLog::LogLevel::detail, "");
                BCLog::Out(BCLog::LogLevel::detail,
                           fmt::format(" Experiment: {}", experiments[type]->Name()));
                BCLog::Out(BCLog::LogLevel::detail,
                           fmt::format(" ============{}",
                               std::string(experiments[type]->Name().size(), '=')));
                BCLog::Out(BCLog::LogLevel::detail,
                        fmt::format("  {:<9}  {:<9}  {:<9}  {:<10}",
                        "Theory", "Data", "Uncert.", "Residue"));
                BCLog::Out(BCLog::LogLevel::detail,
                        fmt::format("  {:-<9}  {:-<9}  {:-<9}  {:-<10}",
                        "", "", "", ""));
                lastType = type;
            }
            BCLog::Out(BCLog::LogLevel::detail,
                    fmt::format("  {:.3e}  {:.3e}  {:.3e}  {:>.3e}",
                        prediction, x[4], x[5], residue));
        }
//#pragma omp critical
    }

    if(first) {
        BCLog::Out(BCLog::LogLevel::detail,
                fmt::format("{:<2}  {:<10}  {:<24}",
                    "It", "LogL", "Non. Pert. Params"));
        BCLog::Out(BCLog::LogLevel::detail,
                fmt::format("{:-<2}  {:-<10}  {:-<24}",
                    "", "", ""));
        first = false;
    }

    if(count++ < 20)
        BCLog::Out(BCLog::LogLevel::detail,
                fmt::format("{:>2d}  {:<.3e}  ({:<.4f}, {:<.4f}, {:<.4f}, {:<.4f}, {:<.4f}, {:<.4f})",
                    count, logl, g[0], g[1], g[2], g[3], g[4], g[5]));

    return -0.5*logl;
}

double NonPertFit::Simpson(const size_t& nx, const double& dx, const std::vector<double>& f, double& err) {
    double simp, errd, trpz;
    size_t ms = 0;
    if(dx <= 0) return 0;
    if(nx <= 1) simp = 0;
    else if(nx == 2) {
        simp = (f[0]+f[1])/2.0;
        errd = (f[0]-f[1])/2.0;
    } else {
        ms = nx % 2;

        double add = 0;
        size_t nz = nx;
        if(ms == 0) {
            add = (9.0*f[nx-1]+19.0*f[nx-2]-5*f[nx-3]+f[nx-4])/24.0;
            nz--;
        }

        if(nz == 3) {
            simp = (f[0]+4*f[1]+f[2])/3.0;
            trpz = (f[0]+2*f[1]+f[3])/2.0;
        } else {
            double se = f[1];
            double s0 = 0;
            size_t nm1 = nz - 1;
            for(size_t i = 3; i < nm1; i = i + 2) {
                size_t im1 = i - 1;
                se += f[i];
                s0 += f[im1];
            }
            simp = (f[0]+4*se+2*s0+f[nz-1])/3.0;
            trpz = (f[0]+2*se+2*s0+f[nz-1])/2.0;
        }

        errd = trpz - simp;
        simp = simp + add;
    }

    if(fabs(simp) > 1E-10) err = errd/simp;
    else err = 0.0;

    simp *= dx;

    return simp;
}

// ---------------------------------------------------------
void NonPertFit::InitResBos() {
    YAML::Node expYAML = YAML::LoadFile(global_settings -> GetSettingString("ExperimentFile"));
    for(auto experiment : expYAML["Experiments"]) {
        auto tmp = std::shared_ptr<Experiment>(new Experiment(experiment["experiment"].as<Experiment>()));
        experiments[tmp -> Id()] = tmp;
        experiments[tmp -> Id()] -> Init();
    }
}

void NonPertFit::CalculateCorrelationMatrix() const {
    BCLog::Out(BCLog::LogLevel::summary, fmt::format(""));
    BCLog::Out(BCLog::LogLevel::summary,
                fmt::format(" Correlation Matrix"));
    BCLog::Out(BCLog::LogLevel::summary,
                fmt::format(" =================="));
    BCLog::Out(BCLog::LogLevel::summary,
                fmt::format(" List of correlations between the variables:"));
    BCLog::Out(BCLog::LogLevel::summary, fmt::format(""));
    for(unsigned i = 0; i < GetNVariables(); ++i) {
        double var_i = (i < fMCMCStatistics_AllChains.variance.size()) 
            ? fMCMCStatistics_AllChains.variance[i]
            : std::numeric_limits<double>::infinity();
        for(unsigned j = i+1; j < GetNVariables(); ++j) {
            double var_j = (j < fMCMCStatistics_AllChains.variance.size()) 
                ? fMCMCStatistics_AllChains.variance[j]
                : std::numeric_limits<double>::infinity();
            double covar_ij = (i < fMCMCStatistics_AllChains.covariance.size()
                    && j < fMCMCStatistics_AllChains.covariance[i].size()) 
                ? fMCMCStatistics_AllChains.covariance[i][j] 
                : std::numeric_limits<double>::infinity();
            double corr_ij = std::numeric_limits<double>::infinity();
            if(std::isfinite(covar_ij) && std::isfinite(var_i) && std::isfinite(var_j))
                corr_ij = covar_ij / sqrt(var_i * var_j);
            else if (i < fH2Marginalized.size() && j < fH2Marginalized[i].size()
                    && fH2Marginalized[i][j])
                corr_ij = fH2Marginalized[i][j] -> GetCorrelationFactor();
            else if (j < fH2Marginalized.size() && i < fH2Marginalized[j].size()
                    && fH2Marginalized[j][i])
                corr_ij = fH2Marginalized[j][i] -> GetCorrelationFactor();
            BCLog::Out(BCLog::LogLevel::summary,
                        fmt::format("  Corr({}, {}) = {}",
                        GetVariable(i).GetLatexNameWithUnits().data(),
                        GetVariable(j).GetLatexNameWithUnits().data(),
                        corr_ij));
        }
    } 
    BCLog::Out(BCLog::LogLevel::summary, fmt::format(""));
}

// ---------------------------------------------------------
// double NonPertFit::LogAPrioriProbability(const std::vector<double>& pars)
// {
//     // return the log of the prior probability p(pars)
//     // If you use built-in priors, leave this function commented out.
// }

// ---------------------------------------------------------
// void NonPertFit::CalculateObservables(const std::vector<double>& pars)
// {
//     // Calculate and store obvserables. For example:
//     GetObservable(0) = pow(pars[0], 2);
// }
