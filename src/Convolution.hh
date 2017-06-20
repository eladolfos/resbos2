#ifndef CONVOLUTION_HH
#define CONVOLUTION_HH

#include <map>
#include <cmath>
#include <vector>
#include <thread>
#include <functional>
#include <string>

#include "Enums.hh"
//#include "sqlite3.h"

namespace Utility  {
    class Grid2D;
    class PDF;
    class Hoppet;
}

namespace Process {
    class Process;
}

namespace IO {
    class Settings;
}

namespace Calc {
  
    // Class to preform the convolutions
    class Convolution {
        public: 
            Convolution(double muF, double muR, int COrder, Scheme scheme, Process::Process *p) : muF(muF), muR(muR), order(COrder), scheme(scheme), p(p) {
                for(int i = 0; i < nX; i++) {
                    double A = 3.0;
                    double xMin = 1E-8;
                    double zMin = pow(xMin,1/A);
                    double dz = (1-zMin)/nX;
                    double z = zMin + i*dz;
                    xVec.push_back(pow(z,A));
                }
                for(int j = 0; j < nQ; j++) {
                    double dtt = 1.5/(double)nQ;
                    double qBase = 0.1;
                    double tt = 1.0+j*dtt;
                    qVec.push_back(qBase*exp(exp(tt)));
                }
            }
            void GenerateGrid(std::map<std::thread::id,Utility::PDF*> pdfs, Utility::Hoppet *hoppet, Conv); 
            void GenerateGrid(Conv); 
            double GetConv(int pid, double x, double Q, Conv conv) const;
            std::map<int,double> GetConv(double x, double Q, Conv conv) const;
            void SetMuF(double muF);
            void SetMuR(double muR);
            void LoadGrid(IO::Settings*,Conv);
            void SaveGrid(IO::Settings*,Conv);
        private:
            std::map<int, Utility::Grid2D*> Cf, C1f, C2f, C1P1f, C1P2f, C1P1P1f, C2P1f;
            std::vector<double> xVec, qVec;
            Process::Process *p;
            Utility::Hoppet *hoppet;
            std::map<std::thread::id,Utility::PDF*> pdfs;
            double muF, muR;
            int order;
            const int nX = 161, nQ = 36;
            Scheme scheme;

            // Function to test each convolution to compare to old code
            void TestConv(Utility::Grid2D* g);

            // Driver functions to calculate convolutions
            void CalcCf();
            void CalcC1f();
            void CalcC2f();
            void CalcC1P1f();
            void CalcC1P2f();
            void CalcC1P1P1f();
            void CalcC2P1f();

            // Allow convolutions to be preformed in parallel
            std::map<int,Utility::Grid2D*> Parallel(std::function<void(int,std::map<int,Utility::Grid2D*>,std::thread::id)>);
            void ParallelC1(int iQ, std::map<int,Utility::Grid2D*> g, std::thread::id id, int mode);
            void ParallelC2(int iQ, std::map<int,Utility::Grid2D*> g, std::thread::id id, int mode);

            // Actual convolution calculations
            void ConvolveWrapper(int, std::map<int,Utility::Grid2D*>, std::thread::id, std::function<double(int,double,double,std::thread::id)>);
            double C1Conv(int pid, double x, double muF,std::thread::id, int mode);
            double C2Conv(int pid, double x, double muF,std::thread::id, int mode);
            double Convolve(double x, std::function<double(double)>);

            // Integrands and plus functions for convolution calculations
            double C1xF(int pid, double x, double muF, double z, std::thread::id, int mode);
            double C2xF(int pid, double x, double muF, double z, std::thread::id, int mode);
            double SxF(int pid, double x, double muF, double z, std::thread::id, int mode);

            // sqlite3 Database information for loading and storing the grids from run to run
            //sqlite3 *db;
    };

    bool CheckGrid(IO::Settings*,Conv);
}

#endif
