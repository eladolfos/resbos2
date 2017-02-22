#ifndef PHASESPACE_HH
#define PHASESPACE_HH

#include <vector>
#include <map>
#include <iostream>

#include "TLorentzVector.h"
#include "TRandom3.h"

// Class for PhaseSpace calculations
class PhaseSpace {
    public:
        PhaseSpace();
        PhaseSpace(double S,int iMonte=2,int iQt=0,int nPrimaryPart=2);
        double PhaseGen(double *x, std::vector<TLorentzVector> &p);
        double PhaseSpace3(double *x, double &lx1, double &lx2, std::vector<TLorentzVector> &p);
        double x2Phase(double *x, double m12, double m1, double m2, TLorentzVector &p1, TLorentzVector &p2) const;
        double Wresph(double *x, double YG, std::vector<double> &phaseSpace, std::vector<TLorentzVector> &p);
//        std::vector<double> GetPSPoint() { return phaseSpace; };
//        std::vector<TLorentzVector> GetMomentum() { return p;};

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
        double FillMomenta3(double *r, std::vector<TLorentzVector> &p);
        TLorentzVector GetYVect(const double dQ, const TLorentzVector Q, const TLorentzVector X, const TLorentzVector Z) const;
        void AdditionalDecays() {return;};

        int iMonte, iQt, nPrimaryPart, nSecondaryPart;
//        std::vector<TLorentzVector> p;
        std::vector<double> Mass;//, phaseSpace;
        double S, qMin, qMax, qtMin, qtMax;
        bool phiDep;
        TRandom3 rand;

};

#endif
