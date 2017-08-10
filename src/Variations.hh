#ifndef VARIATIONS_HH
#define VARIATIONS_HH

#include "Enums.hh"

#include <string>
#include <map>


namespace Calc {
    class Convolution;

    class Variation {
        public:
            Variation(std::string name, Convolution* conv) : name(name), conv(conv) {SetType(name);};
            Convolution* GetConv() {return conv;}
            void SetPDF(int);
            void SetScales(double, double, double z = 0);
            void SetPostfix();
            std::string GetPostfix() {return postfix;}
            double GetC1() {return C1;}
            double GetC2() {return C2;}
            double GetC3() {return C3;}
        private:
            void SetType(std::string name);
            std::string name, postfix;
            VarType type;
            Convolution* conv;
            int iPDF;
            double C1,C2,C3;
            double muF, muR;
    };
}

#endif
