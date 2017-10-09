#ifndef PROCESS_HH
#define PROCESS_HH

#include <vector>

#include "Enums.hh"

class Electroweak;

namespace IO {
    class Settings;
}

namespace Process {
    typedef std::vector<std::pair<int,int>> Partons;

    class Process {
        public:
            // General setup for the process class
            Process() {}
            virtual Process* Clone() const = 0;
            void Initialize(const IO::Settings &s);

            // Information about the calculation
            double ECM() {return ecm;}
            Electroweak* GetEW() {return ew;}
            virtual Partons GetPartons(int i = 0) = 0;
            virtual void SetInitState() = 0;
            InitialState GetInitState() {return initState;}

            // Information containing to the hard part and matrix element
            virtual double H(const int, const double);
            virtual double H1() {return 0;} 
            virtual double H2(const double Q = 0) {return 0;} 
            virtual double ME(std::vector<double>,std::vector<double>) {return 0;}

        private:
            InitialState initState;
            double ecm;
            Electroweak *ew;

    };

    class DrellYan : protected Process {

    };
}

#endif
