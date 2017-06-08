#ifndef PROCESS_HH
#define PROCESS_HH

#include <map>

namespace IO {
    class Settings *s;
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
            Process();
            void Initialize(Settings *s);
            virtual void CalcDeltaSigma();
            virtual void CalcResummed();
            virtual void CalcAsymptotic();
            Utility::PDF *pdf;
            Utility::Hoppet *hoppet;
            virtual double H1();
            virtual double H2();

        private:
            int AOrder, BOrder, COrder, PertOrder, AsymOrder, DeltaSigmaOrder;
            PhaseSpace *ps;
            Output *output;
            Electroweak *ew;
            Vegas *v;
            std::map<int,Utility::Grid2D*> Cf;
            std::map<int,Utility::Grid2D*> C1f;
            std::map<int,Utility::Grid2D*> C2f;
            std::map<int,Utility::Grid2D*> C1P1f;
            std::map<int,Utility::Grid2D*> C1P1P1f;
            std::map<int,Utility::Grid2D*> C1P2f;
            std::map<int,Utility::Grid2D*> C2P1f;
    };

    class ZU : public Process {
        ZU();
    };

    class ZD : public Process {
        ZD();
    };

    class DYTot : public Process {
        DYTot();
    };

}

#endif
