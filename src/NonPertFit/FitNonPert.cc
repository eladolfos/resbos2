// ***************************************************************
// This file was created using the bat-project script
// for project NonPert.
// bat-project is part of Bayesian Analysis Toolkit (BAT).
// BAT can be downloaded from http://mpp.mpg.de/bat
// ***************************************************************

#include <BAT/BCLog.h>
#include <BAT/BCAux.h>

#include "NonPertFit/NonPertFit.hh"
#include "ResBos/loguru.hpp"

int main()
{
    // Startup logger
    loguru::g_stderr_verbosity = loguru::Verbosity_WARNING;

    // open log file
    BCLog::OpenLog("log.txt", BCLog::detail, BCLog::detail);
    NonPertFit::global_settings = std::unique_ptr<IO::Settings>(new IO::Settings("fitting.config"));

    // create new NonPertFit object
    NonPertFit m(NonPertFit::global_settings -> GetSettingString("FitName"));

    // Set random seed
    m.SetRandomSeed(NonPertFit::global_settings -> GetSetting<unsigned int>("Seed"));

    // set precision
    std::string precision = NonPertFit::global_settings -> GetSettingString("Precision");
    if(precision == "Quick") m.SetPrecision(BCEngineMCMC::kQuick);
    else if(precision == "Medium") m.SetPrecision(BCEngineMCMC::kMedium);
    else if(precision == "High") m.SetPrecision(BCEngineMCMC::kHigh);
    else if(precision == "VeryHigh") m.SetPrecision(BCEngineMCMC::kVeryHigh);

    BCLog::OutSummary("Test model created");

    // Add Data
    BCDataSet data;
    data.ReadDataFromFileTxt(NonPertFit::global_settings -> GetSettingString("DataSet"), 13);
    data.Fix(0); // Fix data type
    data.Fix(1); // Fix QMin
    data.Fix(2); // Fix QMax
    data.Fix(3); // Fix Pt
    data.Fix(6); // Fix dumSys
    data.Fix(7); // Fix dumUnCorr
    data.Fix(9); // Fix <y>
    data.Fix(10); // Fix <Q>
    data.Fix(11); // Fix yk
    data.Fix(12); // Fix efficiency

    // Assign data to the model
    m.SetDataSet(&data);

    // Change the maximum number of prerun steps from 10,000 to 20,000
    // m.SetNIterationsPreRunMax(10);

    //////////////////////////////
    // perform your analysis here

    // Normalize the posterior by integrating it over the full parameter space
    // m.Normalize();

    // Write Markov Chain to a ROOT file as a TTree
    // m.WriteMarkovChain(m.GetSafeName() + "_mcmc.root", "RECREATE");

    // run MCMC, marginalizing posterior
    m.MarginalizeAll(BCIntegrate::kMargMetropolis);

    // run mode finding; by default using Minuit
    m.SetOptimizationMethod(BCIntegrate::kOptMinuit);
    m.FindMode(m.GetBestFitParameters());

    // draw all marginalized distributions into a PDF file
    m.PrintAllMarginalized(m.GetSafeName() + "_plots.pdf");

    // print summary plots
    m.PrintParameterPlot(m.GetSafeName() + "_parameters.pdf");
    m.PrintCorrelationPlot(m.GetSafeName() + "_correlation.pdf");
    m.PrintCorrelationMatrix(m.GetSafeName() + "_correlationMatrix.pdf");
    m.PrintKnowledgeUpdatePlots(m.GetSafeName() + "_update.pdf");

    // print results of the analysis into a text file
    m.PrintSummary();
    m.CalculateCorrelationMatrix();

    // Check data one last time
    std::vector<double> pars = m.GetBestFitParameters();
    std::map<std::string, double> m_pars = m.Parameters(pars);
    for(auto m_par : m_pars) {
        BCLog::Out(BCLog::LogLevel::summary, fmt::format("{} = {}", m_par.first, m_par.second));
    }
    std::vector<double> g{m_pars["g1"], m_pars["g2"], m_pars["g3"], m_pars["g4"], m_pars["g5"], m_pars["g6"]};
    for(auto experiment : m.experiments) experiment.second -> SetGees(g);

    size_t lastType = 0;
    double chi2 = 0;
    std::map<size_t, size_t> nPts;
    std::map<size_t, double> chi2_exp;
    for(unsigned int i = 0; i < m.GetNDataPoints(); ++i) {
        // get data point
        std::vector<double>& x = m.GetDataSet()->GetDataPoint(i).GetValues();

        size_t type = static_cast<size_t>(x[0]);
        double Qmin = x[1];
        double Qmax = x[2];
        double pT = x[3];
       
        if(m.experiments.find(type) == m.experiments.end()) continue;
        if(m.experiments[type] -> calculate == false) continue;
        double norm = m_pars[m.experiments[type] -> Name()];
        if(m.experiments[type] -> Name() == "ATLASy1" || m.experiments[type] -> Name() == "ATLASy2" || m.experiments[type] -> Name() == "ATLASy3" ||
           m.experiments[type] -> Name() == "ATLASy4" || m.experiments[type] -> Name() == "ATLASy5" || m.experiments[type] -> Name() == "ATLASy6") norm = m_pars["ATLASy1"];
        double norm_std = m.experiments[type] -> Norm();
        double prediction = m.experiments[type] -> GetPrediction(Qmin, Qmax, pT, x[11]);
        double residue = (prediction - x[4] - norm)/x[5];
        chi2 += residue*residue;
        if(lastType != type) {
            chi2 += norm;
            nPts[type] = 1;
            chi2_exp[type] = residue*residue + norm*norm;
            BCLog::Out(BCLog::LogLevel::summary, "");
            BCLog::Out(BCLog::LogLevel::summary,
                       fmt::format(" Experiment: {}", m.experiments[type]->Name()));
            BCLog::Out(BCLog::LogLevel::summary,
                       fmt::format(" ============{}",
                           std::string(m.experiments[type]->Name().size(), '=')));
            BCLog::Out(BCLog::LogLevel::summary,
                    fmt::format("  {:<9}  {:<9}  {:<9}  {:<10}",
                    "Theory", "Data", "Uncert.", "Residue"));
            BCLog::Out(BCLog::LogLevel::summary,
                    fmt::format("  {:-<9}  {:-<9}  {:-<9}  {:-<10}",
                    "", "", "", ""));
            lastType = type;
        } else {
            nPts[type] += 1;
            chi2_exp[type] += residue*residue;
        }
        BCLog::Out(BCLog::LogLevel::summary,
                fmt::format("  {:.3e}  {:.3e}  {:.3e}  {:>.3e}",
                    prediction, x[4], x[5], residue));
    }

    BCLog::Out(BCLog::LogLevel::summary, "");
    BCLog::Out(BCLog::LogLevel::summary, " Final Result");
    BCLog::Out(BCLog::LogLevel::summary, " ============");
    size_t totalPts = 0;
    BCLog::Out(BCLog::LogLevel::summary, "   Results Per Experiment:");
    BCLog::Out(BCLog::LogLevel::summary, "   -----------------------");
    for(auto exp : m.experiments) {
        BCLog::Out(BCLog::LogLevel::summary, fmt::format("     Experiment: {}", exp.second -> Name()));
        BCLog::Out(BCLog::LogLevel::summary, fmt::format("     ------------{}", std::string(exp.second -> Name().size(), '-'))); 
        BCLog::Out(BCLog::LogLevel::summary, fmt::format("       Chi2: {:.3f}", chi2_exp[exp.first]));
        BCLog::Out(BCLog::LogLevel::summary, fmt::format("       Pts:  {}", nPts[exp.first]));
        BCLog::Out(BCLog::LogLevel::summary, "");
        totalPts += nPts[exp.first];
    }
    BCLog::Out(BCLog::LogLevel::summary, "");
    BCLog::Out(BCLog::LogLevel::summary, "   Total Results:");
    BCLog::Out(BCLog::LogLevel::summary, "   --------------");
    BCLog::Out(BCLog::LogLevel::summary, fmt::format("     Total Chi2: {:.3f}", chi2));
    size_t dof = totalPts - m.GetNVariables();
    BCLog::Out(BCLog::LogLevel::summary, fmt::format("     N_dof: {}", dof));
    BCLog::Out(BCLog::LogLevel::summary, fmt::format("     Chi2/N_dof: {:.3f}", chi2/static_cast<double>(dof)));
    BCLog::Out(BCLog::LogLevel::summary, "");

    // close log file
    BCLog::OutSummary("Exiting");
    BCLog::CloseLog();

    return 0;
}
