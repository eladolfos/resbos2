#ifndef PROCESS_HH
#define PROCESS_HH

#include <map>
#include <vector>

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
    class Grid2D;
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
        private:
            int AOrder, BOrder, COrder, PertOrder, AsymOrder, DeltaSigmaOrder;
            double ecm, AsymScale;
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
