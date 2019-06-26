#include <functional>
#include "hoppet_v1.h"
#include "ResBos/HoppetInterface.hh"

namespace Utility {

    // Need a global instance of the pdf in order to initialize Hoppet correctly. Put in the namespace to avoid
    // issues in other parts of the code
    LHAPDF::PDF* Instance;
    std::mutex Hoppet::hoppetMutex;

    // Clean up Hoppet
    Hoppet::~Hoppet() {};

    // Function needed to pass the output of LHAPDF6 to Hoppet
    void LHAsub(const double& x, const double& Q, double *res) {
        std::vector<double> xfxVec;
        Instance -> xfxQ(x,Q,xfxVec);
        for(size_t i = 0; i < xfxVec.size(); i++) {
            res[i] = xfxVec[i];
        }
    }

    // Initialize Hoppet
    //      Input: PDF, charm mass, bottom mass, top mass
    Hoppet::Hoppet(LHAPDF::PDF *p, const double& mc, const double& mb, const double& mt) {
        const double ymax = log(1E8);
        const double dy = 0.1;
        const double Qmin = 1.2;
        const double Qmax = 2E10;
        const double dlnlnQ = dy/4;
        const int nloop = 3;
        const int order = -6;
        const int factscheme = 1;
        hoppetStartExtended(ymax,dy,Qmin,Qmax,dlnlnQ,nloop,order,factscheme);
        hoppetSetPoleMassVFN(mc,mb,mt);
        Instance = p;
        hoppetPreEvolve(Instance -> alphasQ(91.18),91.18,3,1,1.3); 
        hoppetCachedEvolve(LHAsub);
        //double f[13];
        //hoppetEval(0.01,91.18,f);
        //for(int i = 0; i < 13; i++) {
        //    std::cout << f[i] << "  " << Instance -> xfxQ(i-6,0.01,91.18) << std::endl;
        //}
    }

    // Function to switch the PDF set and restart the internal Hoppet grid to allow for PDF error sets
    void Hoppet::SwitchSet(LHAPDF::PDF *p) {
        Instance = p;
        hoppetPreEvolve(Instance -> alphasQ(91.18),91.18,3,1,1.3); 
        hoppetCachedEvolve(LHAsub);
        //double f[13];
        //hoppetEval(0.01,91.18,f);
        //for(int i = 0; i < 13; i++) {
        //    std::cout << f[i] << "  " << Instance -> xfxQ(i-6,0.01,91.18) << std::endl;
        //}
    }

    // Function that interfaces between using 3 one digit numbers to a 3 digit number needed by Hoppet to obtain the different convolutions
    // with the splitting functions
    //      Input: energy, partonic x, first splitting function, (optional) second splitting function, (optional) third splitting function
    //      Output: a map of the splitting function results for each parton
    std::map<int, double> Hoppet::GetConvolution(double x, double Q, int i, int j, int k) {
        int nloop = 100*k+10*j+i;
        double f[13];
        std::map<int,double> result;

        {
//            std::lock_guard<std::mutex> lock(hoppetMutex);
            hoppetEvalSplit(x,Q,nloop,-1,f);
        }
        for(int l = 0; l < 13; l++) result[l-6] = f[l]/x;
        return result;
    }

    // Function that interfaces between using 3 one digit numbers to a 3 digit number needed by Hoppet to obtain the different convolutions
    // with the splitting functions
    //      Input: energy, partonic x, first splitting function, (optional) second splitting function, (optional) third splitting function
    //      Output: splitting function result for a given parton
    double Hoppet::GetConvolution(int pid, double x, double Q, int i, int j, int k) {
        double f[13];
        int nloop = 100*k+10*j+i;
        hoppetEvalSplit(x,Q,nloop,-1,f);
        return f[pid+6]/x;
    }

    double Hoppet::GetConvolution(int pid, double x, double Q, Splitting split) {
        double f[13];
        int nloop = static_cast<int>(split);
        hoppetEvalSplit(x,Q,nloop,-1,f);
        return f[pid+6]/x;
    }

}
