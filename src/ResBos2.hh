#ifndef RESBOS2_HH
#define RESBOS2_HH

#include "Process.hh"
#include "Pdf.hh"
#include "HoppetInterface.hh"
#include "Settings.hh"
#include "ThreadPool.hh"
#include "ProcessFactory.hh"
#include "Enums.hh"
#include "Convolution.hh"
#include "Resummation.hh"
#include "Asymptotic.hh"
#include "DeltaSigma.hh"
#include "Grid3D.hh"
#include "Crossing.hh"
#include "Vegas.hh"
#include "Variations.hh"
#include "Utility.hh"

#include <algorithm>

// Global Variables
std::mutex pdfThreadMutex;
ThreadPool *pool;
std::thread::id mainThread;

// Grid Generation Functions
std::map<std::string,Utility::Grid3D*> GridGen(Process::Process* p, IO::Settings* s, Grids g);
std::vector<double> GetVect(std::string);
void WriteHeader(IO::Settings* s, std::ofstream &output, Grids g);

// Variations (Scale and PDF)
std::vector<Calc::Variation*> GetVariations(IO::Settings *s, Process::Process *p, Utility::Hoppet *h, Calc::Convolution *c);

//#include <cxxopts.hpp>

#endif
