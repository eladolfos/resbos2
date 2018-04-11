#ifndef PARTICLE_HH
#define PARTICLE_HH

#include "ResBos/FourVector.hh"

class Particle {
    public:
        // Constructors
        Particle() = default;
        Particle(const int& pid_, const FourVector& mom_, const int& status_, const std::pair<int,int>& cols_ = std::make_pair(0,0)) 
            : pid{pid_}, mom{mom_}, status{status_}, cols{cols_} {}

        // Destructor
        ~Particle() = default;

        // Getters
        int PID() const {return pid;}
        int Status() const {return status;}
        FourVector Mom() const {return mom;}
        std::pair<int,int> Cols() const {return cols;}
        int Col() const {return cols.first;}
        int Acol() const {return cols.second;}
        bool isFinal() const;
        double Px() const {return mom.Px();}
        double Py() const {return mom.Py();}
        double Pz() const {return mom.Pz();}
        double E() const {return mom.E();}
        double M() const {return mom.M();}
        size_t Mother1() const {return mother1;}
        size_t Mother2() const {return mother2;}
        size_t Daughter1() const {return daughter1;} 
        size_t Daughter2() const {return daughter2;}

        // Setters
        void SetPID(const int& pid_) {pid = pid_;}
        void SetStatus(const int& status_) {status = status_;}
        void SetMom(const FourVector& mom_) {mom = mom_;}
        void SetCols(const std::pair<int,int>& cols_) {cols = cols_;}
        void SetMothers(const size_t& m1, const size_t& m2) {mother1 = m1; mother2 = m2;}
        void SetDaughters(const size_t& d1, const size_t& d2) {daughter1 = d1; daughter2 = d2;}

    private:
        int pid, status;
        FourVector mom;
        std::pair<int,int> cols;
        size_t mother1, mother2;
        size_t daughter1, daughter2;
};

#endif
