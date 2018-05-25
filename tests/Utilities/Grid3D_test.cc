#include "gtest/gtest.h"
#include "Grid3D_test.hh"

TEST_F(Grid3DTest, FindersGetters) {
    for(int i = 1; i <= 10; i++)
        EXPECT_EQ(test -> GetX(std::distance(test -> FindX(1),test -> FindX(i))),i);

    for(int i = 1; i <= 10; i++)
        EXPECT_EQ(test -> GetY(std::distance(test -> FindY(1),test -> FindY(i))),i);

    for(int i = 1; i <= 10; i++)
        EXPECT_EQ(test -> GetZ(std::distance(test -> FindZ(1),test -> FindZ(i))),i);

    for(unsigned int i = 0; i < 10; i++)
        for(unsigned int j = 0; j < 10; j++)
            for(unsigned int k = 0; k < 10; k++)
                EXPECT_EQ(test -> FindPoint(i,j,k),test -> FindPoint(test -> GetX(i), test -> GetY(j), test -> GetZ(k)));
}

TEST_F(Grid3DTest, Interpolate) {
    for(int i = 1; i < 30; i++) {
        for(int j = 1; j < 30; j++) {
            for(int k = 1; k < 30; k++) {
                double x = i/30.;
                double y = j/30.;
                double z = k/30.;
                EXPECT_LT(fabs(test -> Interpolate(x,y,z) - test -> Interpolate(y,x,z)), 1E-12);
                EXPECT_LT(fabs(test -> Interpolate(x,y,z) - test -> Interpolate(x,z,y)), 1E-12);
                EXPECT_LT(fabs(test -> Interpolate(x,y,z) - test -> Interpolate(y,x,z)), 1E-12);
                EXPECT_LT(fabs(test -> Interpolate(x,y,z) - test -> Interpolate(y,z,x)), 1E-12);
                EXPECT_LT(fabs(test -> Interpolate(x,y,z) - test -> Interpolate(z,y,x)), 1E-12);
                EXPECT_LT(fabs(test -> Interpolate(x,y,z) - test -> Interpolate(z,x,y)), 1E-12);
            }
        }
    }
}

