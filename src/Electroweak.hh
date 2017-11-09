#ifndef ELECTROWEAK_HH
#define ELECTROWEAK_HH

namespace IO {
    class Settings;
}

class Electroweak {
    public:
        Electroweak(IO::Settings &s);
        double GetSW2() const {return SW2;}
        double GetZCoupl() const {return zcoupl;}
        double GetACoupl() const {return acoupl;}
    private:
        double SW2, zcoupl, acoupl;
};

#endif
