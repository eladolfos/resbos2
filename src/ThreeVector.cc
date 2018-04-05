#include <stdexcept>
#include <cmath>
#include <iostream>

#include "ResBos/ThreeVector.hh"

ThreeVector::ThreeVector(const double& px, const double& py, const double& pz) {
    p[0] = px;
    p[1] = py;
    p[2] = pz;
}

ThreeVector::ThreeVector(const std::vector<double>& p_) {
    if(p_.size() != 3) throw std::runtime_error("Three Vector only given " + std::to_string(p_.size()) + " parameters, but expects 3 parameters");
    p = {p_[0],p_[1],p_[2]};
}

ThreeVector::ThreeVector(const double* p_) {
    int size = *(&p_+1)-p_;
    if(size != 3) throw std::runtime_error("Three Vector only given " + std::to_string(size) + " parameters, but expects 3 parameters");
    p = {p_[0],p_[1],p_[2]};
}

ThreeVector::ThreeVector(const ThreeVector& other) {
    p = other.p;
}

void ThreeVector::SetPxPyPz(const double& px, const double& py, const double& pz) {
    p = {px,py,pz};
}

void ThreeVector::SetPxPyPz(const std::vector<double>& p_) {
    if(p_.size() != 3) throw std::runtime_error("Three Vector only given " + std::to_string(p_.size()) + " parameters, but expects 3 parameters");
    p = {p_[0],p_[1],p_[2]};
}

void ThreeVector::SetPxPyPz(const double* p_) {
    int size = *(&p_+1)-p_;
    if(size != 3) throw std::runtime_error("Three Vector only given " + std::to_string(size) + " parameters, but expects 3 parameters");
    p = {p_[0],p_[1],p_[2]};
}

double ThreeVector::Dot(const ThreeVector& other) const {
    return *this * other;
}

ThreeVector& ThreeVector::operator=(const ThreeVector& other) {
    p = other.p;

    return *this;
}

ThreeVector& ThreeVector::operator+=(const ThreeVector& other) {
    p[0] += other.p[0];
    p[1] += other.p[1];
    p[2] += other.p[2];

    return *this;
}

ThreeVector& ThreeVector::operator-=(const ThreeVector& other) {
    p[0] -= other.p[0];
    p[1] -= other.p[1];
    p[2] -= other.p[2];

    return *this;
}

ThreeVector& ThreeVector::operator*=(const double& scale) {
    p[0] *= scale;
    p[1] *= scale;
    p[2] *= scale;

    return *this;
}

ThreeVector& ThreeVector::operator/=(const double& scale) {
    p[0] /= scale;
    p[1] /= scale;
    p[2] /= scale;

    return *this;
}

double ThreeVector::operator*(const ThreeVector& other) const {
    return p[0]*other.p[0] + p[1]*other.p[1] + p[2]*other.p[2];
}

ThreeVector ThreeVector::operator-() const {
   return ThreeVector(-p[0],-p[1],-p[2]);
}

ThreeVector ThreeVector::operator+() const {
    return ThreeVector(*this);
}

ThreeVector ThreeVector::operator*(const double& scale) const {
    return ThreeVector(*this)*=scale;
}

ThreeVector ThreeVector::operator/(const double& scale) const {
    return ThreeVector(*this)/=scale;
}

ThreeVector ThreeVector::operator+(const ThreeVector& other) const {
    return ThreeVector(*this)+=other;
}

ThreeVector ThreeVector::operator-(const ThreeVector& other) const {
    return ThreeVector(*this)-=other;
}

bool ThreeVector::operator==(const ThreeVector& other) const {
    return p==other.p;
}

double ThreeVector::operator()(const int& i) const {
    return p[i];
}

double ThreeVector::operator[](const int& i) const {
    return p[i];
}

double& ThreeVector::operator()(const int& i) {
    return p[i];
}

double& ThreeVector::operator[](const int& i) {
    return p[i];
}

std::ostream& operator<<(std::ostream& os, const ThreeVector& vec) {
    os << "ThreeVector( " << vec.Px() << ", " << vec.Py() << ", " << vec.Pz() << ")";
    return os;
}

std::istream& operator<<(std::istream& is, ThreeVector& vec) {
    char sep1, sep2, tail, *head;
    double px, py, pz, e;
    if(is >> head >> px >> sep1 >> py >> sep2 >> pz >> tail
      && head == "ThreeVector(" && sep1 == ',' && sep2 == ',' && tail == ')')
        vec = {px,py,pz};
    return is;
}
