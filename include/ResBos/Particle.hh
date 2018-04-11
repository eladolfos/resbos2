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
        bool isFinal() const;

        // Setters
        void SetPID(const int& pid_) {pid = pid_;}
        void SetStatus(const int& status_) {status = status_;}
        void SetMom(const FourVector& mom_) {mom = mom_;}
        void SetCols(const std::pair<int,int>& cols_) {cols = cols_;}

    private:
        int pid, status;
        FourVector mom;
        std::pair<int,int> cols;
};

#endif
