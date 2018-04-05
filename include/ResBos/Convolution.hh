#ifndef CONVOLUTION_HH
#define CONVOLUTION_HH

#include <map>
#include <cmath>
#include <vector>
#include <thread>
#include <functional>
#include <string>

#include "ResBos/Enums.hh"
#include "ResBos/Settings.hh"
#include "ResBos/QCDConst.hh"
//#include "sqlite3.h"

namespace Utility  {
    class Grid2D;
    class PDF;
    class Hoppet;
}

namespace ResBos {
  
    typedef std::map<int,Utility::Grid2D*> Grid2D;
    // Class to preform the convolutions
    class Convolution {
        public: 
            Convolution(int COrder, Scheme scheme, ResBos *r, const IO::Settings &s);
            Convolution(const Convolution&);
            void SetPDFs(std::map<std::thread::id,Utility::PDF*> pdfs) {this -> pdfs = pdfs;}
            void GenerateGrid(Process::Process *p, std::map<std::thread::id,Utility::PDF*> pdfs, Utility::Hoppet *hoppet, Conv); 
            void GenerateGrid(Process::Process *p, Conv conv);
            double GetConv(Process::Process* p, int pid, double x, double Q, Conv conv);
            std::map<int,double> GetConv(Process::Process* p, double x, double Q, Conv conv) const;
            void SetHoppet(Utility::Hoppet *h) {hoppet = h;}
            void SetGrid(Conv,Grid2D);
            Grid2D GetGrid(Conv);
            void SetC1C2C3(double C1, double C2, double C3) {this -> C1 = C1; this -> C2 = C2; this -> C3 = C3;}
        private:
            std::map<int, Utility::Grid2D*> Cf, C1f, C2f, C1P1f, C1P2f, C1P1P1f, C2P1f;
            std::vector<double> xVec, qVec;
            ResBos *r;
            Utility::Hoppet *hoppet;
            std::map<std::thread::id,Utility::PDF*> pdfs;
            double muF, muR;
            int order;
            const int nX = 161, nQ = 36;
            Scheme scheme;
            double C1, C2, C3;

            // Function to test each convolution to compare to old code
            void TestConv(Utility::Grid2D* g) const;

            // Driver functions to calculate convolutions
            void CalcCf(Process::Process *p);
            void CalcC1f();
            void CalcC2f();
            void CalcC1P1f();
            void CalcC1P2f();
            void CalcC1P1P1f();
            void CalcC2P1f();

            // Allow convolutions to be preformed in parallel
            std::map<int,Utility::Grid2D*> Parallel(std::function<void(int,std::map<int,Utility::Grid2D*>,std::thread::id)>) const;
            void ParallelC1(int iQ, std::map<int,Utility::Grid2D*> g, std::thread::id id, int mode);
            void ParallelC2(int iQ, std::map<int,Utility::Grid2D*> g, std::thread::id id, int mode);

            // Actual convolution calculations
            void ConvolveWrapper(int, std::map<int,Utility::Grid2D*>, std::thread::id, std::function<double(int,double,double,std::thread::id)>);
            double C1Conv(int pid, double x, double muF,std::thread::id, int mode);
            double C2Conv(int pid, double x, double muF,std::thread::id, int mode);
            double G1Conv(int pid, double x, double muF, int mode) const;
            double Convolve(double x, std::function<double(double)>) const;

            // Functions for CSS scheme dependence, must be run each time since grids are stored in CFG format to make more universal
            double SchemeDependence(Process::Process*,int,double,double,Conv) const;
            double HCxF(Process::Process*,int,double,double,double,int) const;

            // Integrands and plus functions for convolution calculations
            double C1xF(int pid, double x, double muF, double z, std::thread::id, int mode);
            double C2xF(int pid, double x, double muF, double z, std::thread::id, int mode);
            double SxF(int pid, double x, double muF, double z, std::thread::id, int mode);
            double G1xF(int pid, double x, double muF, double z, int mode) const;

            // Scale variation of the C functions
            double ScaleVariation(Process::Process*,int,int,double,double);

            // sqlite3 Database information for loading and storing the grids from run to run
            //sqlite3 *db;
    };

    bool CheckGrid(IO::Settings*,Conv);
}

#endif
