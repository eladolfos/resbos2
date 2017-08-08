#ifndef VARIATIONS_HH
#define VARIATIONS_HH

#include "Enums.hh"

#include <string>
#include <map>


namespace Calc {
    class Convolution;

    typedef std::map<ConvValues,Convolution*> ConvMapVar;

    class Variation {
        public:
            Variation(std::string name, ConvMapVar conv) : name(name), conv(conv) {SetType(name);};
            ConvMapVar GetConvMap() {return conv;}
        private:
            void SetType(std::string name);
            std::string name;
            VarType type;
            ConvMapVar conv;
    };
}

#endif
