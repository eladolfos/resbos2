#include <cmath>

#include "ResBos/FourVector.hh"
#include "ResBos/ThreeVector.hh"
#include "ResBos/Histogram.hh"

using namespace ResBos;
typedef HistogramCollection HC;

// All histograms desired for output should be defined here. Below are some basic examples
// For additional details, please see the ResBos2 Manual
void HC::InitializeHists() {
    // Create histograms for the pt of the electron and positron, with 100 bins from 0 to 100 GeV
    AddHistogram(100,0,100,"pt_e");
    AddHistogram(100,0,100,"pt_p");

    // Create a histogram for the transverse momentum of the intermediate boson
    // This is done using bins defined in a std::vector<double> 
    // You need to define all the bin edges (See manual for details)
    std::vector<double> qtBins = {
        0.0, 2.0, 4.0, 6.0, 8.0, 10., 12., 14., 16., 18.,
        20., 22., 24., 26., 28., 30., 35., 40., 45., 50.,
        55., 60., 70., 80., 90., 100, 120, 140, 160, 180,
        200, 250, 300, 350, 400, 500, 600
    };
    AddHistogram(qtBins,"qt");
    AddHistogram(qtBins,"qtNorm");

    std::vector<double> qtBins2 = {
        0.0,1.0,2.0,3.0,4.0,5.0,6.0,7.0,8.0,9.0,10.,
        11.,12.,13.,14.,15.,16.,17.,18.,19.,20.,21.,
        22.,23.,24.,25.,26.,27.,28.,29.,30.,31.,32.,
        33.,34.,35.,36.,37.,38.,39.,40.,41.,42.,43.,
        44.,45.,50.,55.,60.,65.,70.,75.,80.,85.,90.,
        95.,100
    };
    AddHistogram(qtBins2,"qt2");
    AddHistogram(qtBins2,"qt2y0");
    AddHistogram(qtBins2,"qt2y12");
    AddHistogram(qtBins2,"qt2y24");

    std::vector<double> qtLogBins = {
        -1,-0.9,-0.8,-0.7,-0.6,-0.5,-0.4,-0.3,-0.2,-0.1,0.0,
        0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1.0,1.1,1.2,1.3,
        1.4,1.5,1.6,1.7,1.8,1.9,2
    };
    AddHistogram(qtLogBins,"qtLog");
    AddHistogram(qtLogBins,"qtLogy0");
    AddHistogram(qtLogBins,"qtLogy12");
    AddHistogram(qtLogBins,"qtLogy24");
}

// Here all the histograms are filled. They can be accessed through the hists 
// map by the use of the above name.
// For additional details, please see the ResBos2 Manual
bool HC::FillHists(const std::vector<int>& pids, const std::vector<FourVector>& momenta, const double& wgt) {
    // Load the momentum into four vectors associated with the name of the particle
    FourVector electron, positron, Zboson;
    for(size_t i = 0; i < pids.size(); ++i) {
        if(pids[i] == 11) electron = momenta[i];
        else if(pids[i] == -11) positron = momenta[i];
        else if(pids[i] == 23) Zboson = momenta[i];
    }

    // Calculate the transverse momentum of the electron, positron and Z, and fill the histograms
    hists["pt_e"] -> Fill(electron.Pt(), wgt); 
    hists["pt_p"] -> Fill(positron.Pt(), wgt); 
    hists["qt"] -> Fill(Zboson.Pt(), wgt);
    hists["qt2"] -> Fill(Zboson.Pt(), wgt);
    hists["qtLog"] -> Fill(log10(Zboson.Pt()), wgt);
    if(std::abs(Zboson.Rapidity()) < 0.05) {
        hists["qt2y0"] -> Fill(Zboson.Pt(), wgt);
        hists["qtLogy0"] -> Fill(log10(Zboson.Pt()), wgt);
    } else if(std::abs(Zboson.Rapidity()) < 1.25 and std::abs(Zboson.Rapidity()) > 1.15) {
        hists["qt2y12"] -> Fill(Zboson.Pt(), wgt);
        hists["qtLogy12"] -> Fill(log10(Zboson.Pt()), wgt);
    } else if(std::abs(Zboson.Rapidity()) > 2.2) {
        hists["qt2y24"] -> Fill(Zboson.Pt(), wgt);
        hists["qtLogy24"] -> Fill(log10(Zboson.Pt()), wgt);
    }

    // Transverse momentum can also be calculated from the electron and positron
    hists["qtNorm"] -> Fill((electron+positron).Pt(), wgt);

    // This is a flag to let the ResBos code know if the filling was preformed successfully.
    return true;
}

// At the end, if you wish to preform any actions on the histogram as a whole, that can be preformed here.
// For additional details, please see the ResBos2 Manual
bool HC::Finalize() {
    // Here we normalize the qtNorm histogram to 1
    hists["qtNorm"] -> Normalize();

    // This is a flag to let the ResBos code know if the finalization was preformed successfully.
    return true;
}
