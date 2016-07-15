#include "Root.hh"
#include "Error.hh"

namespace ROOT {
    std::vector<Particle*> Particles;
    int nParticles;
    double wgt;

    RootOutput::RootOutput(std::string filename) {
        fOut = new TFile(filename.c_str(),"RECREATE"); 

        tree = new TTree("Events","Events");

        tree -> Branch("nParticles",&nParticles);
        tree -> Branch("Particles","std::vector<Particle*>",&Particles,64000,99);
        tree -> Branch("wgt",&wgt);
    }

    void RootOutput::AddProcessInfo(Process *p) {
        double ECM = p -> GetECM();
        int iBeam = p -> GetiBeam();
        TString Process = p -> GetProcess();
        TString PDF = p -> GetPDFInfo();
        int A = p -> GetAOrder(), B = p -> GetBOrder(), C = p -> GetCOrder(), H = p -> GetHOrder();
        int PDFNum = p -> GetPDFNum();

        TTree *ProcessInfo = new TTree("ProcessInfo", "ProcessInfo");
        ProcessInfo -> Branch("ECM", &ECM);
        ProcessInfo -> Branch("iBeam", &iBeam);
        ProcessInfo -> Branch("Process", &Process);
        ProcessInfo -> Branch("PDF", &PDF);
        ProcessInfo -> Branch("PDFNum", &PDFNum);
        ProcessInfo -> Branch("AOrder", &A);
        ProcessInfo -> Branch("BOrder", &B);
        ProcessInfo -> Branch("COrder", &C);
        ProcessInfo -> Branch("HOrder", &H);

        
        ProcessInfo -> Fill();

        ProcessInfo -> Write();

        delete ProcessInfo;
    }

    void RootOutput::AddData(std::vector<Particle*> parts, double wgtIn) {
        Particles.resize(parts.size());
        for(int i = 0; i < parts.size(); i++) {
            Particles[i] = parts[i];
        }

        wgt = wgtIn;

        std::cout << "here" << std::endl;
        std::cout << Particles[0]->PID() << std::endl;
        std::cout << Particles[1]->PID() << std::endl;
        tree -> Fill();
        std::cout << "here" << std::endl;
    }

    void RootOutput::CloseROOT() {
        fOut -> Write();
        fOut -> Close();
    }
};
