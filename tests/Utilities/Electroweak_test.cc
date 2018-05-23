#include "gtest/gtest.h"
#include "Electroweak_test.hh"

TEST_F(ElectroweakTest, Couplings) {
    // Check sin(theta_w)^2
    EXPECT_LT(fabs(ewOnShell->GetSW2()-0.2222323395619453), 5E-16);
    EXPECT_LT(fabs(ewPole->GetSW2()-0.2222323395619453), 5E-16);
    EXPECT_LT(fabs(fabs(ewComplex->GetSW2())-0.2223501575660604), 5E-16);

    // Check alpha0
    EXPECT_LT(fabs(ewOnShell->GetAlpha0()-0.007534773506087804), 5E-16);
    EXPECT_LT(fabs(ewPole->GetAlpha0()-0.007534773506087804), 5E-16);
    EXPECT_LT(fabs(fabs(ewComplex->GetAlpha0())-0.007543602834179484), 5E-16);

    // Check acoupl
    EXPECT_LT(fabs(ewOnShell->GetACoupl()-0.0473423781863769), 5E-16);
    EXPECT_LT(fabs(ewPole->GetACoupl()-0.0473423781863769), 5E-16);
    EXPECT_LT(fabs(fabs(ewComplex->GetACoupl())-0.0473978544909148), 5E-16);

    // Check zcoupl
    EXPECT_LT(fabs(ewOnShell->GetZCoupl()-0.1369502833513832), 5E-16);
    EXPECT_LT(fabs(ewPole->GetZCoupl()-0.1369502833513832), 5E-16);
    EXPECT_LT(fabs(fabs(ewComplex->GetZCoupl())-0.1370533776374083), 5E-16);

    // Check wcoupl
    EXPECT_LT(fabs(ewOnShell->GetWCoupl()-0.05325775073926699), 5E-16);
    EXPECT_LT(fabs(ewPole->GetWCoupl()-0.05325775073926699), 5E-16);
    EXPECT_LT(fabs(fabs(ewComplex->GetWCoupl())-0.05329190567003856), 5E-16);
};
