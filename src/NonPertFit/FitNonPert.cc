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

    // Testing
//    double prediction2;
//    auto t0 = std::chrono::system_clock::now();
//    for(size_t i = 0; i < m.GetNDataPoints(); ++i) {
//        // get data point
//        std::vector<double>& x = m.GetDataSet()->GetDataPoint(i).GetValues();
//
//        int type = x[0];
//        double Qmin = x[1];
//        double Qmax = x[2];
//        double pT = x[3];
//        
//        if(type == 4) {
//            std::cout << pT << " " << m.experiments[0] -> GetPrediction(Qmin,Qmax,pT,1.0) << " " << x[4] << std::endl;
//        }
//    }
//    auto t1 = std::chrono::system_clock::now();
//    std::chrono::duration<double> elapsed = t1 - t0;
//    std::cout << elapsed.count() << std::endl;
//    throw;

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
    std::vector<double> g{m_pars["g1"], m_pars["g2"], m_pars["g3"]};
    for(auto experiment : m.experiments) experiment.second -> SetGees(g);

    size_t lastType = 0;
    double chi2 = 0;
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
        double prediction = norm*m.experiments[type] -> GetPrediction(Qmin, Qmax, pT, x[11]);
        double residue = (prediction - x[4])/x[5];
        chi2 += residue*residue;
        if(lastType != type) {
            nPts[type] = 1;
            chi2_exp[type] = residue*residue;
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
        }
        BCLog::Out(BCLog::LogLevel::summary,
                fmt::format("  {:.3e}  {:.3e}  {:.3e}  {:>.3e}",
                    prediction, norm*x[4], x[5], residue));
    }

    BCLog::Out(BCLog::LogLevel::summary, "");
    BCLog::Out(BCLog::LogLevel::summary, " Final Result");
    BCLog::Out(BCLog::LogLevel::summary, " ============");
    BCLog::Out(BCLog::LogLevel::summary, fmt::format("  Total Chi2: {}", chi2));
    BCLog::Out(BCLog::LogLevel::summary, fmt::format("  N_dof: {}", m.GetNDoF()));
    BCLog::Out(BCLog::LogLevel::summary, fmt::format("  Chi2/N_dof: {}", chi2/m.GetNDoF()));
    BCLog::Out(BCLog::LogLevel::summary, "");

    // close log file
    BCLog::OutSummary("Exiting");
    BCLog::CloseLog();

    return 0;
}
