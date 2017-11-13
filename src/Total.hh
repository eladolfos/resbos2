#ifndef TOTAL_HH
#define TOTAL_HH 

#include <vector>
#include <cmath>

#include "Enums.hh"

namespace IO {
    class Settings;
}

namespace Process {
    class Process;
}

namespace ResBos {
    typedef std::vector<std::pair<int,int>> Partons;
    class Resummation;
    class Asymptotic;

    class Total : public Resummation, public Asymptotic {
        public:

        private:
            // Factory variables
            static Registrar registrar;
    };
}

#endif
