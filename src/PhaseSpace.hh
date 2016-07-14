#ifndef PHASESPACE_HH
#define PHASESPACE_HH

#include <vector>
#include <map>

#include "TLorentzVector.h"

class PhaseSpace {
    public:
        double PhaseGen(double *x, std::map<int,TLorentzVector> &p, double *xMass, double s, int nPrimaryPart) const;
        double PhaseSpace3(double *x,std::map<int,TLorentzVector> &pIn,std::map<int,TLorentzVector> &pOut, double &lx1, double &lx2, double *Mass, double S) const;
        double x2Phase(double *x,double m12,double m1,double m2,TLorentzVector &p1,TLorentzVector &p2) const;
        std::vector<double> Wresph(double *x, std::vector<double> limits, std::map<int,TLorentzVector> &p, std::vector<double> Mass, double YG, double S) const;

    private:
        double FillMomenta3(double *r,TLorentzVector pLab1, TLorentzVector pLab2,double yM3,double yM4,double mt,double S, std::map<int,TLorentzVector> &pOut) const;
        int iMonte, iQt;

};

#endif
