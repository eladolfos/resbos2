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
void GridGen(Process::Process* p, IO::Settings* s, Grids g);
std::vector<double> GetVect(std::string);
void WriteHeader(IO::Settings* s, std::ofstream &output, Grids g);

// Variations (Scale and PDF)
std::vector<Calc::Variation*> GetVariations(IO::Settings *s, Process::Process *p, Utility::Hoppet *h, Calc::Convolution *c);

class InputParser{
    public:
        InputParser(const int &argc, char **argv) {
            for(int i = 1; i < argc; ++i) {
                this -> tokens.push_back(std::string(argv[i]));
            }
        }
        const std::string getCmdOption(const std::string &option) const {
            std::vector<std::string>::const_iterator itr;
            itr = std::find(this->tokens.begin(),this->tokens.end(),option);
            if(itr!=this->tokens.end() && ++itr!=this->tokens.end()) {
                return *itr;
            }
            static const std::string empty_string("");
            return empty_string;
        }
    private:
        std::vector<std::string> tokens;
};

#endif
