#include "Vegas_test.hh"
#include "gtest/gtest.h"

TEST_F(VegasTest, TestAll) {
    std::function<double(double*,double)> func = [](double* x, double wgt) {
        return x[0]*x[1]*x[2]*x[3];
    };

    Vegas v(4,0,4,100000,4);
    std::vector<double> low = {0,0,0,0}, high = {1,1,1,1};
    v.SetRange(low,high);
    EXPECT_LT(fabs(v.VEGAS(func)-pow(0.5,4)),fabs(v.GetError()));
}
