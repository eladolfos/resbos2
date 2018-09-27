#ifndef CONVOLUTION_HH
#define CONVOLUTION_HH

#include <map>
#include <vector>
#include <thread>
#include <functional>

#include "ResBos/Enums.hh"
#include "ResBos/QCDConst.hh"

#include "fftwpp/Array.h"
#include "fftwpp/Complex.h"
#include "fftwpp/convolution.h"

const extern std::thread::id mainThread;

namespace Utility {
    class Grid2D;
    class PDF;
    class Hoppet;
}

namespace ResBos {
    class ResBos;
}

namespace Beam {
    typedef std::map<int,Utility::Grid2D*> ConvGrid;
    typedef std::map<std::thread::id,Utility::PDF*> PDFThreads;

    // Class to preform the convolutions and store grids
    class Convolution {
        public:
            // Constructors and Destructors
            Convolution(ResBos::ResBos*, Utility::PDF*, 
                    Utility::Hoppet*,
                    const bool gridGen=true, const int COrder=2, const Scheme=Scheme::CFG, 
                    const double C1=1, const double C2=1, const double C3=1);
            Convolution(const Convolution&);
            virtual ~Convolution();

            // Setters
            void SetPDFs(const PDFThreads pdfs_) {pdfs = pdfs_; pdf = pdfs[mainThread];}
            void SetHoppet(Utility::Hoppet* hoppet_) {hoppet = hoppet_;}
            void SetGridGen(const bool gridGen_) {gridGen = gridGen_;}
            void SetOrder(const int COrder_) {COrder = COrder_;}
            void SetScheme(const Scheme scheme_) {scheme = scheme_;}
            void SetC1C2C3(const double C1_, const double C2_, const double C3_) {
                C1 = C1_*QCD::B0; C2 = C2_; C3 = C3_*QCD::B0;
            }

            // Getters
            virtual double GetConv(const int, const double, const double, const Conv) const;
            virtual std::map<int,double> GetConv(const double, const double, const Conv) const;
            virtual ConvGrid GetGrid(const Conv) const;

            // Generate Grid
            void GenerateGrid(PDFThreads,Utility::Hoppet*,Conv);
            void GenerateGrid(Conv conv);

            void CalcC1fFFT();

        private:
            // Driver functions to calculate convolutions
            void CalcCf(); 
            void CalcC1f(); 
            void CalcC2f(); 
            void CalcC1P1f(); 
            void CalcC1P2f(); 
            void CalcC1P1P1f(); 
            void CalcC2P1f(); 

            double C1qq(const double&);
            double C1qg(const double&);
            double C1gq(const double&);

            // Allow convolutions to be preformed in parallel
            ConvGrid Parallel(std::function<void(int,ConvGrid,std::thread::id)>) const;
            void ParallelC1(int, ConvGrid, int, std::thread::id id=mainThread);
            void ParallelC2(int, ConvGrid, int, std::thread::id id=mainThread);
            void ConvolveWrapper(int,ConvGrid,std::thread::id,
                                 std::function<double(int,double,double,std::thread::id)>);

            // Actual convolution calculations
            double CConv(int, double, double, std::thread::id id=mainThread) const;
            double C1Conv(int, double, double, int mode=0, std::thread::id id=mainThread) const;
            double C2Conv(int, double, double, int mode=0, std::thread::id id=mainThread) const;
            double G1Conv(int, double, double, int mode=0, std::thread::id id=mainThread) const;
            double Convolve(double, std::function<double(double)>) const;

            // Functions for CSS scheme dependence, must be run each time since grids will
            // be stored in CFG format to make more universal
            double SchemeDependence(int,double,double,Conv) const;
            double HCxF(int,double,double,double,int) const;

            // Integrands and plus functions for convolution calculations
            double C1xF(int,double,double,double,int,std::thread::id id=mainThread) const;
            double C2xF(int,double,double,double,int,std::thread::id id=mainThread) const;
            double SxF(int,double,double,double,int,std::thread::id id=mainThread) const;
            double G1xF(int,double,double,double,int,std::thread::id id=mainThread) const;

            // Scale variation of the C functions
            double ScaleVariation(int,int,double,double) const;

            // Variables
            ResBos::ResBos *resbos;
            Utility::PDF *pdf;
            ConvGrid Cf, C1f, C2f, C1P1f, C1P2f, C1P1P1f, C2P1f, G1f, G1P1f;
            std::vector<double> xVec, qVec;
            Utility::Hoppet *hoppet;
            std::map<std::thread::id, Utility::PDF*> pdfs;
            double muF, muR;
            int COrder;
            const int nX = 161, nQ = 36;
            Scheme scheme;
            double C1, C2, C3;
            bool gridGen;
    };
}

#endif
