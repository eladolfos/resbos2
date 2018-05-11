#ifndef RESBOS_HH
#define RESBOS_HH

namespace ResBos {

enum class BDF;

class Beam;
class Process;
class Calculation;

class ResBos {
    public:
        ResBos(Process p,Calculation c, std::pair<Beam,Beam> b) : process_{p}, calculation_{c}, beam_{b};
        Beam beam1() const {return beam_.first;}
        Beam beam2() const {return beam_.second;}
        Process process() const {return process_;}
        Calculation calculation() const {return calculation_;}
        std::map<BDF,double> GetBeamMap(int,int,double,double) const;
        double GetCxFCxF(double,double,int) const;

    private:
        std::pair<Beam,Beam> beam_;
        Process process_;
        Calculation calculation_;
};

}

#endif
