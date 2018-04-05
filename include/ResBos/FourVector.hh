#ifndef FOURVECTOR_HH
#define FOURVECTOR_HH

#include <vector>
#include <array>
#include <iosfwd>

class ThreeVector;

class FourVector {
    public:
        // Constructors
        FourVector() = default;
        FourVector(const double&, const double&, const double&, const double&);
        FourVector(const std::vector<double>&);
        FourVector(const double*);
        FourVector(const std::array<double,4>& p_) : p{p_} {}
        FourVector(const FourVector&);
        constexpr FourVector(FourVector&&) = default;

        // Getters
        double Px() const {return p[0];}
        double Py() const {return p[1];}
        double Pz() const {return p[2];}
        double E() const {return p[3];}
        double M2() const {return (*this)*(*this);}
        double M() const;
        double Pt2() const;
        double Pt() const;
        double Rapidity() const;
        ThreeVector GetVect() const;
        
        // Setters
        void SetPxPyPzE(const double&, const double&, const double&, const double&);
        void SetPxPyPzE(const std::vector<double>&);
        void SetPxPyPzE(const double*);
        void SetPxPyPzE(const std::array<double,4>& p_) {p = p_;}
        void SetPx(const double& px) {p[0] = px;}
        void SetPy(const double& py) {p[1] = py;}
        void SetPz(const double& pz) {p[2] = pz;}
        void SetE(const double& e) {p[3] = e;}
        void SetVectM(const ThreeVector&, const double&);

        // Functions
        void Boost(const ThreeVector&);
        void Boost(const double&, const double&, const double&);
        ThreeVector BoostVector() const;
        double Dot(const FourVector&) const;

        // Operator Overloads
        FourVector& operator=(const FourVector&); 
        FourVector& operator+=(const FourVector&);
        FourVector& operator-=(const FourVector&);
        FourVector& operator*=(const double&);
        FourVector& operator/=(const double&);

        double operator*(const FourVector&) const;
        FourVector operator-() const;
        FourVector operator+() const;
        FourVector operator*(const double&) const;
        FourVector operator/(const double&) const;
        FourVector operator+(const FourVector&) const;
        FourVector operator-(const FourVector&) const;

        // Comparison Operators
        bool operator==(const FourVector&) const;
        bool operator!=(const FourVector& other) const {return !(*this == other);}

        // Access Operators
        double operator()(const int&) const; 
        double operator[](const int&) const;
        double& operator()(const int&); 
        double& operator[](const int&);

        // Stream Operators
        friend std::ostream& operator<<(std::ostream&, const FourVector&); 
        friend std::istream& operator>>(std::istream&, FourVector&); 

    private:
        std::array<double,4> p;
};

#endif
