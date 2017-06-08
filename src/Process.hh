#ifndef PROCESS_HH
#define PROCESS_HH

#include <map>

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

        private:
            int AOrder, BOrder, COrder, PertOrder, AsymOrder, DeltaSigmaOrder;
            //PhaseSpace *ps;
            //Output *output;
            //Electroweak *ew;
            //Vegas *v;
            std::map<int,Utility::Grid2D*> Cf;
            std::map<int,Utility::Grid2D*> C1f;
            std::map<int,Utility::Grid2D*> C2f;
            std::map<int,Utility::Grid2D*> C1P1f;
            std::map<int,Utility::Grid2D*> C1P1P1f;
            std::map<int,Utility::Grid2D*> C1P2f;
            std::map<int,Utility::Grid2D*> C2P1f;
    };

    class ZU : public Process {
        public:
            static Process* Create() { return new ZU(); };
            double H1();
            double H2(const int nf);
    };

    class ZD : public Process {
        public:
            static Process* Create() { return new ZD(); };
            double H1();
            double H2(const int nf);
    };

    class DYTot : public Process {
        public:
            static Process* Create() { return new DYTot(); };
            double H1();
            double H2(const int nf);
    };

}

#endif
