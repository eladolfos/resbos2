#include "SudGrid.hh"

// Function to insert data into an octnode, and ensure that it is the only point in that octant
void OctNode::Insert(OctPoint *dataPt){
    if(isLeaf()) {
        if(data == nullptr) {
            data = dataPt;
            return;
        } else {
            OctPoint *dataOld = data;
            data = nullptr;
            for(int i = 0; i < 8; ++i) {
                TVector3 newOrigin;
                newOrigin.SetX(origin.X() + halfDimension.X() * (i&4 ? 0.5 : -0.5));
                newOrigin.SetY(origin.Y() + halfDimension.Y() * (i&2 ? 0.5 : -0.5));
                newOrigin.SetZ(origin.Z() + halfDimension.Z() * (i&1 ? 0.5 : -0.5));
                TVector3 newHalf = halfDimension;
                newHalf *= 0.5;
                children[i] = new OctNode(newOrigin, newHalf);
            }
            children[GetOctant(dataOld->GetPosition())] -> Insert(dataOld);
            children[GetOctant(dataPt->GetPosition())] -> Insert(dataPt);
        }
    } else {
        children[GetOctant(dataPt->GetPosition())] -> Insert(dataPt);
    }
}

// Calculate the number of points within a given volume in the octtree
void OctNode::GetPoints(const TVector3 &min, const TVector3 &max, std::vector<OctPoint*> &results) const {
    if(isLeaf()) {
        if(data!=nullptr) {
            const TVector3 &p = data -> GetPosition();
            if(p.X() > max.X() || p.Y() > max.Y() || p.Z() > max.Z()) return;
            if(p.X() < min.X() || p.Y() < min.Y() || p.Z() < min.Z()) return;
            results.push_back(data);
        }
    } else {
        for(int i = 0; i < 8; ++i) {
            TVector3 cmax = children[i] -> GetOrigin() + children[i] -> GetHalfDim();
            TVector3 cmin = children[i] -> GetOrigin() - children[i] -> GetHalfDim();

            if(cmax.X() < min.X() || cmax.Y() < min.Y() || cmax.Z() < min.Z()) continue;
            if(cmin.X() > max.X() || cmin.Y() > max.Y() || cmin.Z() > max.Z()) continue;

            children[i] -> GetPoints(min,max,results);
        }
    }
}

// Same as above, but parent function to be called on the entire tree
void OctTree::GetPoints(const TVector3 &min, const TVector3 &max, std::vector<OctPoint*> &results) const{
    root.GetPoints(min,max,results);
}

// Functions to attempt to interpolate the octtree to obtain a value at a new place
// Does not work correctly right now
std::vector<double> OctNode::Phi(std::vector<double> r) const {
    double r0 = 5.0;
    std::vector<double> results(r.size());
    for(int i = 0; i < r.size(); i++) {
        results[i] = r[i]*r[i]*log(r[i]/r0);
    }

    return results;
}

std::vector<double> OctNode::GetWeights(std::vector<OctPoint*> results) const {
    std::vector<double> wgt(results.size());
    std::vector<double> r(results.size());
    TMatrixD A(results.size(),results.size());
    for(int i = 0; i < results.size(); i++) {
        for(int j = 0; j < results.size(); j++) {
            TVector3 diff = results[i]->GetPosition()-results[j]->GetPosition();
            r[j] = diff.Mag();
        }
        std::vector<double> v = Phi(r);
        for(int j = 0; j < results.size(); j++) {
            A[i][j] = v[j];
            if(i==j) A[i][j] = 0;
            if(v[j]!=v[j] && i!=j) std::cout << r[j] << std::endl;
//            std::cout << A[i][j] << std::endl;
        }
    }

    A.Invert();

    for(int i = 0; i < results.size(); i++) {
        for(int j = 0; j < results.size(); j++) {
            wgt[i] = A[i][j]*results[j]->GetData();
        }
    }

    return wgt;
}

OctPoint* OctNode::Interpolate(const TVector3 &point, const TVector3 &plus, const TVector3 &minus) const {
    std::vector<OctPoint*> results;
    GetPoints(point-minus,point+plus,results);
    std::vector<double> wgts = GetWeights(results);
    std::vector<double> r(results.size());
    for(int j = 0; j < results.size(); j++) {
        r[j] = (point - results[j]->GetPosition()).Mag();
    }
    std::vector<double> v = Phi(r);

    double fi = 0;
    for(int i = 0; i < results.size(); i++) {
        fi += wgts[i]*v[i];
    }

    OctPoint *p = new OctPoint(point,fi);

    return p;
}
