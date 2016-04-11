#ifndef INTERPOLATE_H
#define INTERPOLATE_H

#include <vector>
#include <algorithm>
#include <iterator>
#include <cstdlib>
#include <iostream>
#include <cmath>
#include "grid.h"

class MGrid;

inline std::vector<double>::iterator locate(const double x, std::vector<double>& x_) {
    return std::lower_bound(x_.begin(), x_.end(), x);
}//End locate
double polin3(int l, int m, int n, double x1, double x2, double x3, std::vector<double> y,  std::vector<double> x1_, std::vector<double> x2_, std::vector<double> x3_);
double polint(int n, double x, const std::vector<double> x_, const std::vector<double> y_);
double ratint(int n, double x, const std::vector<double> x_, const std::vector<double> y_);

#endif
