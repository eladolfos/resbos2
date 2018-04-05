#ifndef THREEVECTOR_HH
#define THREEVECTOR_HH

#include <vector>
#include <array>
#include <iosfwd>

class ThreeVector;

class ThreeVector {
    public:
        // Constructors
        ThreeVector() = default;
        ThreeVector(const double&, const double&, const double&);
        ThreeVector(const std::vector<double>&);
        ThreeVector(const double*);
        ThreeVector(const std::array<double,3>& p_) : p{p_} {}
        ThreeVector(const ThreeVector&);
        constexpr ThreeVector(ThreeVector&&) = default;

        // Getters
        double Px() const {return p[0];}
        double Py() const {return p[1];}
        double Pz() const {return p[2];}
        
        // Setters
        void SetPxPyPz(const double&, const double&, const double&);
        void SetPxPyPz(const std::vector<double>&);
        void SetPxPyPz(const double*);
        void SetPxPyPz(const std::array<double,3>& p_) {p = p_;}
        void SetPx(const double& px) {p[0] = px;}
        void SetPy(const double& py) {p[1] = py;}
        void SetPz(const double& pz) {p[2] = pz;}

        // Functions
        double Dot(const ThreeVector&) const;

        // Operator Overloads
        ThreeVector& operator=(const ThreeVector&); 
        ThreeVector& operator+=(const ThreeVector&);
        ThreeVector& operator-=(const ThreeVector&);
        ThreeVector& operator*=(const double&);
        ThreeVector& operator/=(const double&);

        double operator*(const ThreeVector&) const;
        ThreeVector operator-() const;
        ThreeVector operator+() const;
        ThreeVector operator*(const double&) const;
        ThreeVector operator/(const double&) const;
        ThreeVector operator+(const ThreeVector&) const;
        ThreeVector operator-(const ThreeVector&) const;

        // Comparison Operators
        bool operator==(const ThreeVector&) const;
        bool operator!=(const ThreeVector& other) const {return !(*this == other);}

        // Access Operators
        double operator()(const int&) const; 
        double operator[](const int&) const;
        double& operator()(const int&); 
        double& operator[](const int&);

        // Stream Operators
        friend std::ostream& operator<<(std::ostream&, const ThreeVector&); 
        friend std::istream& operator>>(std::istream&, ThreeVector&); 

    private:
        std::array<double,3> p;
};

#endif
