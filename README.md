test

#  ResBos2
## Version 2.0.0 
[Download](https://gitlab.msu.edu/resummation/ResBos2/repository/archive.zip) Current Version

### Table of Contents
1. [Description](#description)
2. [Installation](#installation)
  1. [Requirements](#requirements)
  2. [How To Install](#how-to-install)
3. [Usage](#usage)
4. [Particle Processes](#particle-processes)
5. [References](#references)
6. [Bug Reporting](#bug-reporting)
7. [Contact Us](#contact-us)

### Description 
ResBos is a monte-carlo program to obtain fully differential cross-sections for
different processes including the effects of resummation. A list of all available
processes can be found below and the order in which the process is calculated to
is noted after each process.

### Installation 
First you need to download most recent version of the code from the link above.

#### Requirements 
1. C++11: Used for the functionality that was added, and to not require BOOST libraries
2. ROOT: Used for creating the histograms
3. LHAPDF: Used for allowing the user to use any desired PDF

#### How To Install
1. Run ./configure with the desired options
2. Run make
3. Run make install

### Usage 


### Particle Processes

The following table summarizes all the particle processes that included inside the code for the given version, along with
the references to the papers related to the process.

Process | Fixed Order | Resummed Order | References
--------|-------------|----------------|-----------
W/Z/A   | NNLO        | NNLL           | 1-4,9,12,13
Higgs   | NNLO        | NNLL           | 9,10,19
Higgs MSSM | NLO      | NNLL           | 8,14,15
AA      | NLO         | NNLL           | 5,7,11,16-18
ZZ      | NLO         | NLL            | 6
H+Jet   | NLO         | NLL            | 

### References
1. [The nonperturbative regime in QCD resummation for guage boson production at hadron colliders]()
2. [Effects of QCD resummation on distributions of leptons from the decay of electroweak vector bosons]()
3. [Testing multiple gluon dynamics at the Tevatron]()
4. [Soft gluon effects on lepton pairs at hadron colliders]()
5. [Photon pair production with soft gluon resummation in hadronic interactions]()
6. [Higgs boson production at hadron colliders with soft gluon effects. 1. Backgrounds]()
7. [Diphoton background to Higgs boson production at the LHC with soft gluon effects]() 
8. [QCD corrections to scalar production via heavy quark fusion at hadron colliders]()
9. [Higgs production: A comparison of parton showers and resummation]()
10. [Higgs boson production at the LHC with soft gluon effects]()
11. [Diphoton production in gluon fusion at small transverse momentum]()
12. [Tevatron Run-1 Z boson data and Collins-Soper-Sterman resummation formalism]()
13. [Universality of the Collins-Soper-Sterman nonperturbative function in gauge boson production]()
14. [Heavy-flavor effects in soft gluon resummation for electroweak boson production at hadron colliders]() 
15. [Transverse momentum resummation for Higgs boson produced via b anti-b fusion at hadron colliders]()
16. [All-orders resummation for diphoton production at hadron colliders]()
17. [Calculation of prompt diphton production cross-sections at Tevatron and LHC energies]()
18. [Gluon-gluon contributions to the production of continuum diphoton pairs at hadron colliders]()
19. [Resummation Effects in the Search of SM Higgs Boson at Hadron Colliders]()

### Bug Reporting

### Contact Us
