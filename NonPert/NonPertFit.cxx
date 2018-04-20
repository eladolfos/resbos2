// ***************************************************************
// This file was created using the bat-project script.
// bat-project is part of Bayesian Analysis Toolkit (BAT).
// BAT can be downloaded from http://mpp.mpg.de/bat
// ***************************************************************

#include <BAT/BCMath.h>
#include "NonPertFit.h"

#include <iostream>

// ---------------------------------------------------------
NonPertFit::NonPertFit(const std::string& name)
    : BCModel(name)
{
    // Define parameters here in the constructor.
    // Also define their priors, if using built-in priors.
    // For example:
    AddParameter("g1", 0, 2, "g_{1}", "");
    AddParameter("g2", 0, 2, "g_{2}", "");
    AddParameter("g3", 0, 0.5, "g_{3}", "");
    AddParameter("bmax", 0.5, 1.5, "b_{max}","");
    AddParameter("Q0", 0.5, 2, "Q_{0}","");
    SetPriorConstantAll();

    InitResBos();
    // Define observables here, too. For example:
    // AddObservable("mu_squared", 1, 4, "#mu^{2}", "[GeV^{2}]");
}

// ---------------------------------------------------------
NonPertFit::~NonPertFit()
{
    // destructor
    delete pdf;
    delete hoppet;
    delete process;
    delete resbos;
}

// ---------------------------------------------------------
double NonPertFit::LogLikelihood(const std::vector<double>& pars)
{
    // return the log of the conditional probability p(data|pars).
    // This is where you define your model.
    // BCMath contains many functions you will find helpful.
    std::vector<double> g{pars[0],pars[1],pars[2]};
    double bMax = pars[3];
    double Q0 = pars[4];

    resbos -> SetNonPertCoefficients(g);
    resbos -> SetBMax(bMax);
    resbos -> SetQ0(Q0);

    double logl = 0;
    double prediction = 0;
    std::vector<double> result = resbos -> GetCalc(91.18,1.25,0);
    for(auto res : result) {
        if(res != res) prediction += 1E99;
        else if(res < 0) prediction += 1E99;
        else {
            prediction += res;
        }
    }
    logl += BCMath::LogGaus(prediction,440,36);

    prediction = 0;
    result = resbos -> GetCalc(91.18,5.75,0);
    for(auto res : result) {
        if(res != res) prediction += 1E99;
        else if(res < 0) prediction += 1E99;
        else {
            prediction += res;
        }
    }
    logl += BCMath::LogGaus(prediction,535,36);

    return logl;
}

// ---------------------------------------------------------
void NonPertFit::InitResBos() {
    std::vector<std::string> cfgFiles{"resbos.config","standard.dat","cuts.dat"};
    IO::Settings settings(cfgFiles);
    pdf = new Utility::PDF(settings);
    std::map<std::thread::id,Utility::PDF*> pdfs;
    int nThreads = 4;
    pool = new ThreadPool(nThreads);
    pool -> GetIDs();
    std::vector<std::thread::id> ids(nThreads);
    for(int i = 0; i < nThreads; ++i) {
        pdfs[pool->GetID(i)] = new Utility::PDF(settings);
    }
    pdfs[std::this_thread::get_id()] = pdf;
    mainThread = std::this_thread::get_id();
    hoppet = new Utility::Hoppet(pdf -> GetPDF(), settings.GetSetting<double>("mc"), settings.GetSetting<double>("mb"), settings.GetSetting<double>("mt"), 36);

    // Setup the process class
    process = Process::Process::Instantiate(settings.GetSetting<std::string>("Process"),settings);
    if(process == NULL) throw std::runtime_error("Process: Invalid Process type");

    // Setup the calculation class
    resbos = new ResBos::Resummation(settings,process);
    resbos -> SetPDF(pdf);
    resbos -> SetHoppet(hoppet);
    resbos -> Setup(process,settings,pdfs);
    resbos -> GridSetup(process,settings,pdfs);

    delete pool;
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
