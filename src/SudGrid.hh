#ifndef SUDGRID_HH
#define SUDGRID_HH

#include <vector>
#include <map>
#include <cstdlib>
#include <cmath>
#include <iostream>

#include "TMath.h"
#include "TVector3.h"
#include "TMatrixD.h"
#include "TVectorD.h"
#include "TDecompLU.h"
#include "TDecompSVD.h"

// Class to store an OctPoint to allow for classes to be stored in an octtree
class OctPoint {
    public:
        OctPoint(const TVector3 &position, double data) : position(position), data(data) {};
        TVector3 GetPosition() const {return position;};
        double GetData() {return data;};

    private:
        TVector3 position;
        double data;
};

// Class to define a node in an octtree
class OctNode {
    // Octant information is as follows:
    // child:  0    1   2   3   4   5   6   7   
    // x:      -    -   -   -   +   +   +   +   
    // y:      -    -   +   +   -   -   +   +
    // z:      -    +   -   +   -   +   -   +

    public:
        OctNode(const TVector3 &origin, const TVector3 &halfDimension) :
            origin(origin), halfDimension(halfDimension), data(nullptr) {
                // Initially there are no children
                for(int i = 0; i < 8; ++i) children[i] = nullptr;
            }

        ~OctNode() {
            for(int i = 0; i < 8; ++i) delete children[i]; 
        }

        int GetOctant(const TVector3 &point) const {
            int oct = 0;
            if(point.X() >= origin.X()) oct |= 4;
            if(point.Y() >= origin.Y()) oct |= 2;
            if(point.Z() >= origin.Z()) oct |= 1;
            return oct;
        }

        inline bool isLeaf() const {
            return children[0] == nullptr;
        }

        void Insert(OctPoint *dataPt);
        void GetPoints(const TVector3 &min, const TVector3 &max, std::vector<OctPoint*> &results) const;
        TVector3 GetOrigin() const { return origin;};
        TVector3 GetHalfDim() const { return halfDimension;};
        OctPoint* Interpolate(const TVector3 &point, const TVector3 &plus, const TVector3 &minus) const;
    private:
        TVector3 origin;
        TVector3 halfDimension;
        OctNode *children[8];
        OctPoint *data;
        std::vector<double> GetWeights(std::vector<OctPoint*> results) const;
        std::vector<double> Phi(std::vector<double> r) const;
};

// Parent class to store all the information of an octree
class OctTree {
    public:
        OctTree(OctNode root) : root(root) {};
        void GetPoints(const TVector3 &min, const TVector3 &max, std::vector<OctPoint*> &results) const;
        OctNode GetRoot() {return root;};
    private:
        OctNode root;
};

#endif
