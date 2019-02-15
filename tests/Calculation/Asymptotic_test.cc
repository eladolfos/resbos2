#include "gtest/gtest.h"
#include "Asymptotic_test.hh"

TEST_F(AsymptoticTest, C1) {
    EXPECT_CALL(*settingsCSS,GetSettingInt("AsymOrder"))
        .WillOnce(Return(1));
    EXPECT_CALL(*settingsCFG,GetSettingInt("AsymOrder"))
        .WillOnce(Return(1));

    AsymCSS = ResBos::CalculationFactory::Instance().Create("Asymptotic");
    AsymCFG = ResBos::CalculationFactory::Instance().Create("Asymptotic");
    AsymCSS -> Initialize(settingsCSS,resbos);
    AsymCFG -> Initialize(settingsCFG,resbos);

    std::vector<double> resultsCSS = AsymCSS -> GetCalc(Q,qt,y);
    std::vector<double> resultsCFG = AsymCFG -> GetCalc(Q,qt,y);

    for(unsigned int i = 0; i < resultsCSS.size(); ++i) {
        EXPECT_LT(fabs(resultsCSS[i] - resultsCFG[i]), 1E-8);
    }
}

TEST_F(AsymptoticTest, C2) {
    EXPECT_CALL(*settingsCSS,GetSettingInt("AsymOrder"))
        .WillOnce(Return(2));
    EXPECT_CALL(*settingsCFG,GetSettingInt("AsymOrder"))
        .WillOnce(Return(2));

    AsymCSS = ResBos::CalculationFactory::Instance().Create("Asymptotic");
    AsymCFG = ResBos::CalculationFactory::Instance().Create("Asymptotic");
    AsymCSS -> Initialize(settingsCSS,resbos);
    AsymCFG -> Initialize(settingsCFG,resbos);

    std::vector<double> resultsCSS = AsymCSS -> GetCalc(Q,qt,y);
    std::vector<double> resultsCFG = AsymCFG -> GetCalc(Q,qt,y);
                                     
    for(unsigned int i = 0; i < resultsCSS.size(); ++i) {
        EXPECT_LT(fabs(resultsCSS[i] - resultsCFG[i]), 1E-8);
    }
}

TEST_F(AsymptoticTest, C3) {
    EXPECT_CALL(*settingsCSS,GetSettingInt("AsymOrder"))
        .WillOnce(Return(3));
    EXPECT_CALL(*settingsCFG,GetSettingInt("AsymOrder"))
        .WillOnce(Return(3));

    AsymCSS = ResBos::CalculationFactory::Instance().Create("Asymptotic");
    AsymCFG = ResBos::CalculationFactory::Instance().Create("Asymptotic");
    AsymCSS -> Initialize(settingsCSS,resbos);
    AsymCFG -> Initialize(settingsCFG,resbos);

    std::vector<double> resultsCSS = AsymCSS -> GetCalc(Q,qt,y);
    std::vector<double> resultsCFG = AsymCFG -> GetCalc(Q,qt,y);

    for(unsigned int i = 0; i < resultsCSS.size(); ++i) {
        EXPECT_LT(fabs(resultsCSS[i] - resultsCFG[i]), 1E-8);
    }
}
