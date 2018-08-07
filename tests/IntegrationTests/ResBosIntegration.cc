#include "gtest/gtest.h"
#include "ResBosIntegration.hh"

TEST_F(ResBosIntegration, Initialize) {
    EXPECT_CALL(*settings, GetSettingInt("AsymOrder"))
        .WillOnce(Return(1));

    Asym = ResBos::CalculationFactory::Create("Asymptotic");
    Asym -> Initialize(settings,resbos);

    resbos -> SetCalculation(Asym);

    EXPECT_EQ(resbos -> GetECM(), 8000);
}
