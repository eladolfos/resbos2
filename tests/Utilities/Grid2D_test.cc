#include "gtest/gtest.h"
#include "Grid2D_test.hh"

TEST_F(Grid2DTest, FindersGetters) {
    for(int i = 1; i <= 10; i++)
        EXPECT_EQ(test -> GetX(std::distance(test -> FindX(1),test -> FindX(i))),i);

    for(int i = 1; i <= 10; i++)
        EXPECT_EQ(test -> GetY(std::distance(test -> FindY(1),test -> FindY(i))),i);

    for(unsigned int i = 0; i < 10; i++)
        for(unsigned int j = 0; j < 10; j++)
            EXPECT_EQ(test -> FindPoint(i,j),test -> FindPoint(test -> GetX(i), test -> GetY(j)));
}

TEST_F(Grid2DTest, Interpolate) {
    for(int i = 1; i < 100; i++) {
        for(int j = 1; j < 100; j++) {
            double x = i/100.;
            double y = j/100.;
            EXPECT_LT(fabs(test -> Interpolate(x,y) - test -> Interpolate(y,x)), 1E-13);
        }
    }
}
