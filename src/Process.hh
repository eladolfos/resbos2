#ifndef PROCESS_HH
#define PROCESS_HH

#include <map>
#include <vector>
#include "Grid2D.hh"

namespace IO {
    class Settings;
}

class PhaseSpace;
class Output;
class Electroweak;
class Vegas;

namespace Utility {
    class PDF;
    class Hoppet;
}

namespace Process {
   
    typedef std::map<int,Utility::Grid2D*> ConvGrid;
    typedef std::vector<std::pair<int,int>> Partons;

    class Process {
        public:
            Process(){};
            void Initialize(IO::Settings *s){return;};
//            virtual void CalcDeltaSigma() {return;};
//            virtual void CalcResummed() {return;};
//            virtual void CalcAsymptotic() {return;};
            Utility::PDF *pdf;
            Utility::Hoppet *hoppet;
            virtual double H1() {return 0;};
            virtual double H2(const int nf = 0) {return 0;};
            inline double ECM() {return ecm;}
            virtual Partons GetIncoming() {Partons p; return p;}
            inline int GetAsymptoticOrder() {return AsymOrder;}
            inline double GetAsymptoticScale() {return AsymScale;}
            virtual double GetCoupling(double) {return 0.5;}
            inline double GetA1() {return A1;}
            inline double GetA2(int nf) {return A2[nf-3];}
            inline double GetA3(int nf) {return A3[nf-3];}
            inline double GetB1(int nf) {return B1[nf-3];}
            inline double GetB2(int nf) {return B2[nf-3];}
            inline double GetB3(int nf) {return B3[nf-3];}
            double GetCf(int pid, double x, double Q) {return Cf[pid]->Interpolate(x,Q);}
            double GetC1f(int pid, double x, double Q) {return C1f[pid]->Interpolate(x,Q);}
            double GetC2f(int pid, double x, double Q) {return C2f[pid]->Interpolate(x,Q);}
            double GetC1P1f(int pid, double x, double Q) {return C1P1f[pid]->Interpolate(x,Q);}
            double GetC1P1P1f(int pid, double x, double Q) {return C1P1P1f[pid]->Interpolate(x,Q);}
            double GetC1P2f(int pid, double x, double Q) {return C1P2f[pid]->Interpolate(x,Q);}
            double GetC2P1f(int pid, double x, double Q) {return C2P1f[pid]->Interpolate(x,Q);}
        private:
            int AOrder, BOrder, COrder, PertOrder, AsymOrder, DeltaSigmaOrder;
            double ecm, AsymScale;
            double A1;
            std::vector<double> A2,A3,B1,B2,B3;
            //PhaseSpace *ps;
            //Output *output;
            //Electroweak *ew;
            //Vegas *v;
            ConvGrid Cf;
            ConvGrid C1f;
            ConvGrid C2f;
            ConvGrid C1P1f;
            ConvGrid C1P1P1f;
            ConvGrid C1P2f;
            ConvGrid C2P1f;
    };

    class ZU : public Process {
        public:
            static Process* Create() { return new ZU(); };
            double H1();
            double H2(const int nf);
            std::vector<std::pair<int,int>> GetIncoming();
    };

    class ZD : public Process {
        public:
            static Process* Create() { return new ZD(); };
            double H1();
            double H2(const int nf);
            std::vector<std::pair<int,int>> GetIncoming();
    };

    class DYTot : public Process {
        public:
            static Process* Create() { return new DYTot(); };
            double H1();
            double H2(const int nf);
            std::vector<std::pair<int,int>> GetIncoming();
    };

}

#endif
