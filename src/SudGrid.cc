#include "SudGrid.hh"

BoundingBox::BoundingBox(double x[2], double y[2], double z[2]) {
    _x[0] = x[0];
    _x[1] = x[1];
    _y[0] = y[0];
    _y[1] = y[1];
    _z[0] = z[0];
    _z[1] = z[1];
}

bool BoundingBox::Check(double x, double y, double z) {
    if(x < _x[0] || x > _x[1]) return false;
    if(y < _y[0] || y > _y[1]) return false;
    if(z < _z[0] || z > _z[1]) return false;
    return true;
}

BoundingBox *BoundingBox::Divide(int i, int j, int k) {
    double x = GetXHalf(), y = GetYHalf(), z = GetZHalf();
    double xStep = GetXStep(), yStep = GetYStep(), zStep = GetZStep();
    int xSign = 1, ySign = 1, zSign = 1;
    if(i==0) xSign = -1;
    if(j==0) ySign = -1;
    if(k==0) zSign = -1;
}

OctNode::OctNode(double x[2], double y[2], double z[2]) {
    data = nullptr;
    box = new BoundingBox(x,y,z);
}

OctNode::OctNode(BoundingBox *box) {
    data = nullptr;
    this -> box = box;
}

void OctNode::InsertPoint(double x, double y, double z, double val) {
    if(data == nullptr) {
        data = &val;
        return;
    } else {
        Divide();
        int loc = FindChild(x,y,z);
        childs[loc] -> InsertPoint(x,y,z,val);
    }
}

void OctNode::Divide() {
    for(int i = 0; i < 2; i++) {
        for(int j = 0; j < 2; j++) {
            for(int k = 0; k < 2; k++) {
                childs[4*i+2*j+k] = new OctNode(box -> Divide(i,j,k));
            }
        }
    }
}
