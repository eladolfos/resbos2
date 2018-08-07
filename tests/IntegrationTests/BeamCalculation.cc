#include "gtest/gtest.h"
#include "BeamCalculation.hh"

TEST_F(BeamCalculation, PDFHoppet) {
    EXPECT_CALL(*settings,GetSettingInt("AsymOrder"))
        .WillOnce(Return(1));

    Asym = ResBos::CalculationFactory::Create("Asymptotic");
    Asym -> Initialize(settings,resbos);

    std::vector<double> results = Asym -> GetCalc(Q,qt,y);

    EXPECT_GT(results[0], 0);
    EXPECT_LT(results[1]/results[0], 1E-16);
}

TEST_F(BeamCalculation, Convolution) {
    EXPECT_CALL(*settings,GetSettingInt("AsymOrder"))
        .WillOnce(Return(2));

    Asym = ResBos::CalculationFactory::Create("Asymptotic");
    Asym -> Initialize(settings,resbos);

    std::vector<double> results = Asym -> GetCalc(Q,qt,y);

    EXPECT_GT(results[0], 0);
    EXPECT_LT(results[1]/results[0], 1E-15);
}

TEST_F(BeamCalculation, Convolution2) {
    EXPECT_CALL(*settings,GetSettingInt("AsymOrder"))
        .WillOnce(Return(3));

    Asym = ResBos::CalculationFactory::Create("Asymptotic");
    Asym -> Initialize(settings,resbos);

    std::vector<double> results = Asym -> GetCalc(Q,qt,y);

    EXPECT_GT(results[0], 0);
    EXPECT_LT(results[1]/results[0], 1E-15);
}
