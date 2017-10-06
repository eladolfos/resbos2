#ifndef PROCESS_HH
#define PROCESS_HH

#include <map>
#include <vector>
#include "Grid2D.hh"
#include "Grid3D.hh"
#include "Enums.hh"
#include "PhaseSpace.hh"
#include "QCDConst.hh"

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
    class Variation;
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
            virtual Process* Clone() const = 0;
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
            inline double GetA2(int nf, double logB0C1=0) {return A2c[nf-3]-2*A1c*QCD::beta0(nf)*logB0C1;}
            inline double GetA3(int nf, double logB0C1=0) 
                {return A3c[nf-3]+4*pow(QCD::beta0(nf)*logB0C1,2)*A1c-2*logB0C1*(QCD::beta1(nf)*A1c+2*QCD::beta0(nf)*A2c[nf-3]);}
            inline double GetB1(int nf, double logB0C2C1=0) {return B1c[nf-3]-A1c*logB0C2C1;}
            inline double GetB2(int nf, double logB0C2C1=0, double logB0C1=0, double C2 = 0) 
                {return B2c[nf-3]- A2c[nf-3]*logB0C2C1 + 2*QCD::beta0(nf)*(A1c*pow(logB0C1,2)+log(C2)*(B1c[nf-3]-A1c*log(C2)));}
            inline double GetB3(int nf, double logB0C2C1=0, double logB0C1=0, double C2 = 0) 
                {return B3c[nf-3]-A3c[nf-3]*logB0C2C1+2*QCD::beta1(nf)*(A1c*pow(logB0C1,2)+log(C2)*(B1c[nf-3]-A1c*log(C2)))
                        -4.0/3.0*pow(QCD::beta0(nf),2)*(2*A1c*pow(logB0C1,3)+pow(log(C2),2)*(2*A1c*log(C2)-3*B1c[nf-3]))
                        +4*QCD::beta0(nf)*(A2c[nf-3]*pow(logB0C1,2)+log(C2)*(B2c[nf-3]-A2c[nf-3]*log(C2)));}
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

            // Variations
            void SetVariations(std::vector<Calc::Variation*> vars) {variations = vars;};
            std::vector<Calc::Variation*> GetVariations() {return variations;}
            Calc::Variation* GetVariation(int i) {return variations[i];}
            int GetVariationHistogram(std::string,int);

            // Grid Storage and Loading
            bool FindGrids(IO::Settings*);
            std::map<std::string,Utility::Grid3D*> LoadGrids(IO::Settings*);
            void SaveGrids(std::map<std::string,Utility::Grid3D*>);
        protected:
            InitialState initState;
            double ecm;
            bool writeHist;
            int nChannels;
            TFile *f;
            std::vector<Calc::Variation*> variations;
            bool useCKM;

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
            virtual Process* Clone() const { return new ZU(*this);}
            void SetInitState() {initState = InitialState::qq; nChannels=1;}
            double H1();
            double H2(const double nf);
            Partons GetIncoming(int i = 0);
    };

    class ZD : public Process {
        public:
            static Process* Create() { return new ZD(); };
            virtual Process* Clone() const { return new ZD(*this);}
            void SetInitState() {initState = InitialState::qq; nChannels=1;}
            double H1();
            double H2(const double nf);
            Partons GetIncoming(int i = 0);
    };

    class DYTot : public Process {
        public:
            static Process* Create() { return new DYTot(); };
            virtual Process* Clone() const { return new DYTot(*this);}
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
            TH1D* qtHistResum, *phiStarHistResum;
            TH1D* qtHistAsym;
            TH1D* bHist;
            TH1D *qtHistAngular, *A0HistAngular, *A1HistAngular, *A2HistAngular;
            TH1D *A3HistAngular, *A4HistAngular, *A5HistAngular, *A6HistAngular;
            TH1D *A7HistAngular;
            std::vector<TH1D*> varHist;
            std::vector<TH1D*> qtAngularVar;
            std::vector<TH1D*> A0Var, A1Var, A2Var, A3Var, A4Var, A5Var, A6Var, A7Var;
    };

    class WP : public Process {
        public:
            static Process* Create() { return new WP(); };
            virtual Process* Clone() const { return new WP(*this);}
            void SetInitState() {initState = InitialState::qq; nChannels=1;}
            double H1();
            double H2(const double nf);
            Partons GetIncoming(int i = 0);
    };

    class WM : public Process {
        public:
            static Process* Create() { return new WM(); };
            virtual Process* Clone() const { return new WM(*this);}
            void SetInitState() {initState = InitialState::qq; nChannels=1;}
            double H1();
            double H2(const double nf);
            Partons GetIncoming(int i = 0);
    };

    class H0 : public Process {
        public:
            static Process* Create() { return new H0(); };
            virtual Process* Clone() const { return new H0(*this);}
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
