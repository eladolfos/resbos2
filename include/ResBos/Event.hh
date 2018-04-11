#ifndef EVENT_HH
#define EVENT_HH

#include <tuple>

typedef std::tuple<double,double,double,double,double> Scales

class Particle;

class Event {
    public:
        // Constructor
        Event() = default;

        // Destructor
        ~Event() = default;

        // Check to ensure event is built correctly
        bool Check();

        // Setters
        void Clear();
        void Reset();
        void AddParticle(const Particle&);  
        void SetXSec(const double& xsec_) {xsec = xsec_; xsec_vars.push_back(xsec_);}
        void AddXSecVar(const double& xsec_) {xsec_vars.push_back(xsec_);}
        
        // Getters
        std::vector<Particle> Particles() const {return particles;}
        int size() const {return particles.size();}
        double XSec() const {return xsec;}
        std::vector<double> XSecVars() const {return xsec_vars;}
        Scales GetScales(const int& i=0) const {return scales[i];}
        std::vector<Scales> GetScalesVec() const {return scales;}

        // Access Operators
        Particle& operator[](int i) {return particles[i];}
        const Particle& operator[](int i) cosnt {return particles[i];}

        // Conatiner iterators for particles
        Particle& front() {return particles.front();}
        Particle& at(int i) {return particles.at(i);}
        Particle& back() {return particles.back();}

    private:
        double xsec;
        std::vector<Scales> scales;
        std::vector<Particle> particles;
        std::vector<double> xsec_vars;
};

#endif
