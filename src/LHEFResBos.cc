#include <sstream>

#include "LHEF/LHEFResBos.h"
#include "ResBos/Event.hh"
#include "ResBos/Particle.hh"

bool LHEF3FromResBos::SetInit(const Event& event) {

    // Start wtih a clean writer
    writer.headerStream.str("");
    writer.initStream.str("");
    writer.headerStream.clear();
    writer.initStream.clear();

    // Set up arbitrary PDG id's of beam particles.
    // Right now just define as d and dbar
    heprup.IDBMUP = std::make_pair(1,-1);

    // Energy of beam particles given in GeV
    heprup.EBMUP = std::make_pair(event.BeamA(),event.BeamB());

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
    std::vector<double> XSECUP {event.XSec()};
    heprup.XSECUP = XSECUP;

    // The statistical error in the cross sections for the different
    // subprocesses in pb
    std::vector<double> XERRUP {event.XErr()};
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

    // TODO!!!!!!
    // Print ResBos settings
    //std::stringstream ss;
    //settings.WriteFile(setout,true);
    //while(getline(setout,line))
    //    writer.headerBlock() << line << '\n';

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
    for(auto particle : event.Particles()) {
        if(particle.isFinal()) ++hepeup.NUP;
    }

    // The subprocess code for this event (as given in LPRUP)
    hepeup.IDPRUP = 9999999;

    // The weight for this event
    hepeup.XWGTUP = event.XSec();

    // The PDF weights for the two incoming partons. Note that this
    // variable is not present in the current LesHouches accord
    // (<A HREF="http://arxiv.org/abs/hep-ph/0109068">hep-ph/0109068</A>),
    // hopefully it will be present in a future accord.
    hepeup.XPDWUP = std::make_pair(0,0);

    // The scale in GeV used in the calculation of the PDF's in this event
    hepeup.SCALUP = event.Scale();

    // The value of the QED coupling used in this event
    hepeup.AQEDUP = event.AlphaEM(); 

    // The value of the QCD coupling used in this event
    hepeup.AQCDUP = event.AlphaS();

    // Find incoming particles
    size_t in1 = 0, in2 = 0;
    for(size_t i = 0; i < event.size(); ++i) {
        if(event[i].Mother1() == 1 && in1 == 0) in1 = i;
        if(event[i].Mother1() == 2 && in2 == 0) in2 = i;
        if(in1 != 0 && in2 != 0) break;
    }

    // Find resonances
    std::vector<size_t> resonances;
    std::vector<std::pair<size_t,size_t>> decayProducts;
    for(size_t i = 0; i < event.size(); ++i) {
        if(abs(event[i].Status()) != 2) continue;
        resonances.push_back(i);
        decayProducts.push_back(std::make_pair(event[i].Daughter1(),event[i].Daughter2()));
    }

    // To store which particles have already been attached
    std::vector<size_t> attached;

    // The PDG id's for the particle entries in this event.
    // The status codes for the particle entries in this event.
    // Indices for the first and last mother for the particle entries in
    // this event.
    // The colour-line indices (first(second) is (anti)colour) for the
    // particle entries in this event.
    // Lab frame momentum (Px, Py, Pz, E and M in GeV) for the particle
    // entries in this event.
    // Invariant lifetime (c*tau, distance from production to decay in
    // mm) for the particle entries in this event.
    // Spin info for the particle entries in this event given as the
    // cosine of the angle between the spin vector of a particle and the
    // 3-momentum of the decaying particle, specified in the lab frame.
    hepeup.IDUP.push_back(event[in1].PID());
    hepeup.IDUP.push_back(event[in2].PID());
    hepeup.ISTUP.push_back(-1);
    hepeup.ISTUP.push_back(-1);
    hepeup.MOTHUP.push_back(std::make_pair(0,0));
    hepeup.MOTHUP.push_back(std::make_pair(0,0));
    hepeup.ICOLUP.push_back(event[in1].Cols());
    hepeup.ICOLUP.push_back(event[in2].Cols());
    std::vector<double> p{0.0,0.0,event[in1].Pz(),event[in1].E(),event[in1].M()};
    hepeup.PUP.push_back(p);
    p = {0.0,0.0,event[in2].Pz(),event[in2].E(),event[in2].M()};
    hepeup.PUP.push_back(p);
    hepeup.VTIMUP.push_back(0);
    hepeup.VTIMUP.push_back(0);
    hepeup.SPINUP.push_back(9);
    hepeup.SPINUP.push_back(9);

    attached.push_back(in1);
    attached.push_back(in2);

    // Attach resonances
    for(auto loc : resonances) {
        Particle part = event[loc];
        hepeup.IDUP.push_back(part.PID());
        hepeup.ISTUP.push_back(2);
        hepeup.MOTHUP.push_back(std::make_pair(1,2));
        hepeup.ICOLUP.push_back(part.Cols());
        p = {part.Px(),part.Py(),part.Pz(),part.E(),part.M()};
        hepeup.PUP.push_back(p);
        hepeup.VTIMUP.push_back(0);
        hepeup.SPINUP.push_back(9);

        attached.push_back(loc);
    }

    // Attach decay products
    for(size_t i = 0; i < decayProducts.size(); ++i) { 
        Particle daughter1 = event[decayProducts[i].first];
        Particle daughter2 = event[decayProducts[i].second];
        if(abs(daughter1.Status()) != 2) {
            hepeup.IDUP.push_back(daughter1.PID());
            hepeup.ISTUP.push_back(1);
            hepeup.MOTHUP.push_back(std::make_pair(daughter1.Mother1(),daughter1.Mother2()));
            hepeup.ICOLUP.push_back(daughter1.Cols());
            p = {daughter1.Px(),daughter1.Py(),daughter1.Pz(),daughter1.E(),daughter1.M()};
            hepeup.VTIMUP.push_back(0);
            hepeup.SPINUP.push_back(9);

            attached.push_back(decayProducts[i].first);
        }
        if(abs(daughter2.Status()) != 2) {
            hepeup.IDUP.push_back(daughter2.PID());
            hepeup.ISTUP.push_back(1);
            hepeup.MOTHUP.push_back(std::make_pair(daughter2.Mother1(),daughter2.Mother2()));
            hepeup.ICOLUP.push_back(daughter2.Cols());
            p = {daughter2.Px(),daughter2.Py(),daughter2.Pz(),daughter2.E(),daughter2.M()};
            hepeup.VTIMUP.push_back(0);
            hepeup.SPINUP.push_back(9);

            attached.push_back(decayProducts[i].second);
        }
    }

    // Attach remaining particles
    for(size_t i = 0; i < event.size(); ++i) {  
        if(std::find(attached.begin(),attached.end(),i) == attached.end()) continue;

        hepeup.IDUP.push_back(event[i].PID());
        hepeup.ISTUP.push_back(1);
        hepeup.MOTHUP.push_back(std::make_pair(event[i].Mother1(),event[i].Mother2()));
        hepeup.ICOLUP.push_back(event[i].Cols());
        p = {event[i].Px(),event[i].Py(),event[i].Pz(),event[i].E(),event[i].M()};
        hepeup.PUP.push_back(p);
        hepeup.VTIMUP.push_back(0);
        hepeup.SPINUP.push_back(9);
    }

    // A pointer to the current HEPRUP object
    hepeup.heprup = &heprup;

    // The weights associated with this event, as given by the LHAwgt tags
    if(event.WgtDetails()) hepeup.weights_detailed = *(event.WgtDetails());

    // The weights associated with this event, as given by the LHAweights tags
    if(event.WgtCompressed()) hepeup.weights_compressed = *(event.WgtCompressed());

    // Contents of the LHAscales tag
    if(event.LHAScales()) hepeup.scales = *(event.LHAScales());

    // Contents of the LHAweights tag (compressed format)
    if(event.Weights()) hepeup.weights = *(event.Weights());

    // Contents of the LHArwgt tag (detailed format)
    if(event.RWeights()) hepeup.rwgt = *(event.RWeights());

    // Any other attributes
    if(event.EventAttributes()) hepeup.attributes = *(event.EventAttributes());

    // Write the event
    writer.hepeup = hepeup;
    if(writeToFile) writer.writeEvent(&hepeup);

    return true;
}
