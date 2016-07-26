#ifndef SUDGRID_HH
#define SUDGRID_HH

#include <vector>
#include <map>
#include <cstdlib>
#include <cmath>
#include <iostream>

class BoundingBox {
    public:
        BoundingBox(double x[2], double y[2], double z[2]);
        bool Check(double x, double y, double z);
        BoundingBox *Divide(int i, int j, int k);
    private:
        double _x[2], _y[2], _z[2];
        double GetXHalf() {return (_x[1]+_x[0])/2;};
        double GetYHalf() {return (_y[1]+_y[0])/2;};
        double GetZHalf() {return (_z[1]+_z[0])/2;};
        double GetXStep() {return (_x[1]-_x[0])/2;};
        double GetYStep() {return (_y[1]-_y[0])/2;};
        double GetZStep() {return (_z[1]-_z[0])/2;};
};

class OctNode {
    public:
        OctNode(double x[2], double y[2], double z[2]);
        OctNode(BoundingBox *box);
        void InsertPoint(double x, double y, double z, double val);
        void Divide();
        int FindChild(double x, double y, double z);
    private:
        double *data;
        OctNode *childs[8];
        BoundingBox *box;
};

class OctTree {
    public:
    private:
        OctNode root;
};

#endif
