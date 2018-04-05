#ifndef PHASESPACE_HH
#define PHASESPACE_HH

#include <vector>
#include <map>
#include <iostream>

#include "ResBos/FourVector.hh"
#include "ResBos/Random.hh"

class PhaseSpace {
    public:
        PhaseSpace(const Random&);
        PhaseSpace(const Random&, const double& S, const int& iMonte=2, const int& iQt=0, const int& nPrimaryPart=2);
        double PhaseGen(double *x, std::vector<FourVector> &p);
        double PhaseSpace3(double *x, double &lx1, double &lx2, std::vector<FourVector> &p);
        double x2Phase(double *x, double m12, double m1, double m2, FourVector &p1, FourVector &p2) const;
        double Wresph(double *x, double YG, std::vector<double> &phaseSpace, std::vector<FourVector> &p);
//        std::vector<double> GetPSPoint() { return phaseSpace; };
//        std::vector<FourVector> GetMomentum() { return p;};

        //Setters
        void SetECM(double ECM) {S = ECM*ECM;};
        void SetNPrimaryPart(int nPrimaryPart) {this -> nPrimaryPart = nPrimaryPart;};
        void SetIMonte(int iMonte) {this -> iMonte = iMonte;};
        void SetIQt(int iQt) {this -> iQt = iQt;};
        void SetMass(std::vector<double> Mass) {for(size_t i = 0; i < Mass.size(); i++) this -> Mass.push_back(Mass[i]);};
        void SetQRange(double Qmin, double Qmax) { qMin = Qmin; qMax = Qmax;};
        void SetQtRange(double Qtmin, double Qtmax) { qtMin = Qtmin; qtMax = Qtmax;};

    private:
        double YMaximum(double q, double qT);
        double FillMomenta3(double *r, std::vector<FourVector> &p);
        FourVector GetYVect(const double dQ, const FourVector Q, const FourVector X, const FourVector Z) const;
        void AdditionalDecays() {return;};

        int iMonte, iQt, nPrimaryPart, nSecondaryPart;
//        std::vector<FourVector> p;
        std::vector<double> Mass;//, phaseSpace;
        double S, qMin, qMax, qtMin, qtMax;
        bool phiDep;
        Random rand;

};

#endif
