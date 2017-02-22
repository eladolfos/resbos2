#include "Crossing.hh"
#include "Process.hh"

// Use the Brent algorithm to calculate the root of a given function, between x=a and x=b
double Brent::CalcRoot(double a, double b) {
    double fa = GetFunctionValue(a), fb = GetFunctionValue(b), fc;
    if(fa*fb > 0) throw std::runtime_error("No root in given range");
    swap(fa,fb,a,b);
    double c = a;
    mflag = true;
    double s, d =0;
    int i = 0;
    while(fb != 0 && std::abs(b-a) > tol) {
        fc = GetFunctionValue(c);
        if(fa != fc && fb != fc) {
            s = (a*fb*fc)/((fa-fb)*(fa-fc))+(b*fa*fc)/((fb-fa)*(fb-fc))+(c*fa*fb)/((fc-fa)*(fc-fb));
        } else {
            s = b-fb*(b-a)/(fb-fa);
        }
        if((s > std::max((3.0*a+b)/4.0,b) || s < std::min((3.0*a+b)/4.0,b)) ||
                (mflag && std::abs(s-b) >= std::abs(b-c)/2.0) ||
                (!mflag && std::abs(s-b) >= std::abs(c-d)/2.0) ||
                (mflag && std::abs(b-c) < tol) ||
                (!mflag && std::abs(c-d) < tol)) {
            s = (a+b)/2.0;
            mflag = true;
        } else {
            mflag = false;
        }
        double fs = GetFunctionValue(s);
        d = c;
        c = b;
        if(fa*fs < 0) {
            b = s;
            fb = fs;
        } else {
            a = s;
            fa = fs;
        }
        swap(fa,fb,a,b);
    }

    return b;
}

// Function to speed up the calculation of the function for functions that take a while to calculate
double Brent::GetFunctionValue(double a) {
    std::map<double, double>::iterator it = functionGrid.find(a);
    double fa;
    if(it == functionGrid.end()) {
        std::vector<double> Point = {Q,a,y};
        std::vector<double> resum = p -> Resum(Point);
        std::vector<double> asym = p -> Asym(Point);
        fa = resum[0] - asym[0];
    } else {
        fa = it -> second;
    }
    return fa;
}
