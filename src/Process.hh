#ifndef PROCESS_HH
#define PROCESS_HH

#include <map>
#include <vector>
#include "Grid2D.hh"
#include "Enums.hh"
#include "PhaseSpace.hh"

#include "TH1.h"
#include "TFile.h"

namespace IO {
    class Settings;
}

class Output;
class Electroweak;
class Vegas;

namespace Utility {
    class PDF;
    class Hoppet;
}

namespace Calc {
    class Convolution;
    class Resummation;
    class Asymptotic;
    class DeltaSigma;
}

namespace Process {
   
    typedef std::map<int,Utility::Grid2D*> ConvGrid;
    typedef std::vector<std::pair<int,int>> Partons;
    typedef std::map<ConvValues,double> ConvMap;

    class Process {
        public:
            Process() : ps() {};
            void Initialize(IO::Settings *s);
            virtual void Setup(IO::Settings *s) {return;};
            Utility::PDF *pdf;
            Utility::Hoppet *hoppet;
            virtual double H1() {return 0;};
            virtual double H2(const double Q = 0) {return 0;};
            inline double ECM() {return ecm;}
            virtual Partons GetIncoming(int i = 0) = 0;

            virtual double GetCoupling(double) {return 0.5;}
            inline double GetA1() {return A1;}
            inline double GetA2(int nf) {return A2[nf-3];}
            inline double GetA3(int nf) {return A3[nf-3];}
            inline double GetB1(int nf) {return B1[nf-3];}
            inline double GetB2(int nf) {return B2[nf-3];}
            inline double GetB3(int nf) {return B3[nf-3];}
            inline double GetA1c() {return A1c;}
            inline double GetA2c(int nf) {return A2c[nf-3];}
            inline double GetA3c(int nf) {return A3c[nf-3];}
            inline double GetB1c(int nf) {return B1c[nf-3];}
            inline double GetB2c(int nf) {return B2c[nf-3];}
            inline double GetB3c(int nf) {return B3c[nf-3];}
            double GetConvolution(int,double,double,Conv);      
            void SetConvolutions(Calc::Convolution *c) {conv = c;}
            ConvMap CalcMap(int,int,double,double,double);
            virtual double GetYMax(double,double);
            inline Scheme GetScheme() {return scheme;}
            virtual double H(const int, const double);
            virtual void SetInitState() = 0;
            InitialState GetInitState() {return initState;}
            PhaseSpace ps;
            virtual double ME(std::vector<double>,std::vector<double>) {return 0;};

            int GetChannels() {return nChannels;}

            // Histogram functions
            bool WriteHist() {return writeHist;};
            void ToggleWrite() {writeHist = !writeHist;};
            virtual void InitHist() {return;};
            virtual void FillHist(int,double,double) {return;};
            virtual void FinalizeHist(double) {return;}
        protected:
            InitialState initState;
            double ecm;
            bool writeHist;
            int nChannels;
            TFile *f;

        private:
            Beam beam;
            double A1, A1c;
            std::vector<double> A2,A3,B1,B2,B3;
            std::vector<double> A2c,A3c,B1c,B2c,B3c;
            Scheme scheme;
            Calc::Convolution *conv;
            double mt, mh;
            double C1, C2, C3;
            //PhaseSpace *ps;
            //Output *output;
            //Electroweak *ew;
            //Vegas *v;
    };

    class ZU : public Process {
        public:
            static Process* Create() { return new ZU(); };
            void SetInitState() {initState = InitialState::qq; nChannels=1;}
            double H1();
            double H2(const double nf);
            Partons GetIncoming(int i = 0);
    };

    class ZD : public Process {
        public:
            static Process* Create() { return new ZD(); };
            void SetInitState() {initState = InitialState::qq; nChannels=1;}
            double H1();
            double H2(const double nf);
            Partons GetIncoming(int i = 0);
    };

    class DYTot : public Process {
        public:
            static Process* Create() { return new DYTot(); };
            void SetInitState() {initState = InitialState::qq; nChannels=2;}
            void Setup(IO::Settings *s);
            double H1();
            double H2(const double nf);
            Partons GetIncoming(int i = 0);
            double ME(std::vector<double>,std::vector<double>);
            void InitHist();
            void FillHist(int,double,double);
            void FinalizeHist(double);
        private:
            double mz, mw;
            const double GMU = 1.1663787E-5;
            double CAA_E[2], CAA_O[2];
            double CZA_E[2], CZA_O[2];
            double CZZ_E[2], CZZ_O[2];
            TH1D* qtHistResum;
            TH1D* qtHistAsym;
            TH1D* bHist;
    };

    class H0 : public Process {
        public:
            static Process* Create() { return new H0(); };
            void SetInitState() {initState = InitialState::gg; nChannels=1;}
            double GetCoupling(double);
            double H1();
            double H2(const double Q);
            void SetMQ(double mQ) {this -> mQ = mQ;}
            double Ch() {return 11.0/2.0;}
            Partons GetIncoming(int i = 0);
        private:
            double mQ;
    };

}

#endif
