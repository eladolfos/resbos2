#include <sstream>

#include "LHEF/LHEFResBos.h"

bool LHEF3FromResBos::SetInit() {
    
    // Start wtih a clean writer
    writer.headerStream.str("");
    writer.initStream.str("");
    writer.headerStream.clear();
    writer.initStream.clear();

    // Set up arbitrary PDG id's of beam particles.
    // Right now just define as d and dbar
    heprup.IDBMUP = std::make_pair(1,-1);

    // Energy of beam particles given in GeV
    heprup.EBMUP = std::make_pair();

    // The author group for the PDF used for the beams according to the
    // PDFLib specification
    heprup.PDFGUP = std::make_pair(0,0);

    // The id number the PDF used for the beams according to the
    // PDFLib specification
    heprup.PDFSUP = std::make_pair(0,0);

    // Master switch indicating how the ME generator envisages the
    // events weights. Should be interpreted according to the Les Houches accord.
    heprup.IDWTUP = -4; 

    // The number of different subprocesses in this file.
    heprup.NPRUP = 1;

    // The cross sections for the different subprocesses in pb.
    std::vector<double> XSECUP {xsec};
    heprup.XSECUP = XSECUP;

    // The statistical error in the cross sections for the different
    // subprocesses in pb
    std::vector<double> XERRUP {xerr};
    heprup.XERRUP = XERRUP;

    // The maximum event weights (in HEPEIP::XWGTUP) for different subprocesses
    std::vector<double> XMAXUP {0.0};
    heprup.XMAXUP = XMAXUP;

    // The subprocess code for the different subprocesses.
    std::vector<int> LPRUP {9999999};
    heprup.LPRUP = LPRUP;

    // Contents of the LHAinitrwgt tag
    
    // Contents of LHAgenerator tags
    
    // A map of the LHAweightgroup tags, indexed by name
    
    // A map of the LHAweight tags, indexed by name
    
    // Get init information.
    writer.version = 3;

    // Print ResBos settings
    std::stringstream ss;
    settingsPtr->WriteFile(setout,true);
    while(getline(setout,line))
        writer.headerBlock() << line << '\n';

    writer.heprup = heprup;
    writer.init();

    return true;
}

bool LHEF3FromResBos::SetEvent(const Event& event) {
    // Begin filling Les Houches blocks
    hepeup.clear();
    hepeup.resize(0);

    // The number of particle entries in the current event
    hepeup.NUP = 2;
    for(
}
