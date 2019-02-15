#include "gtest/gtest.h"
#include "Resummation_test.hh"

TEST_F(ResummationTest, W210) {
    EXPECT_CALL(*settingsCSS,GetSettingInt("AOrder"))
        .WillOnce(Return(2));
    EXPECT_CALL(*settingsCSS,GetSettingInt("BOrder"))
        .WillOnce(Return(1));
    EXPECT_CALL(*settingsCSS,GetSettingInt("COrder"))
        .WillOnce(Return(0));
    EXPECT_CALL(*settingsCSS,GetSettingInt("HOrder"))
        .WillOnce(Return(0));

    EXPECT_CALL(*settingsCFG,GetSettingInt("AOrder"))
        .WillOnce(Return(2));
    EXPECT_CALL(*settingsCFG,GetSettingInt("BOrder"))
        .WillOnce(Return(1));
    EXPECT_CALL(*settingsCFG,GetSettingInt("COrder"))
        .WillOnce(Return(0));
    EXPECT_CALL(*settingsCFG,GetSettingInt("HOrder"))
        .WillOnce(Return(0));

    ResumCSS = ResBos::CalculationFactory::Instance().Create("Resummation");
    ResumCFG = ResBos::CalculationFactory::Instance().Create("Resummation");
    ResumCSS -> Initialize(settingsCSS,resbos);
    ResumCFG -> Initialize(settingsCFG,resbos);

    std::vector<double> resultsCSS = ResumCSS -> GetCalc(Q,qt,y);
    std::vector<double> resultsCFG = ResumCFG -> GetCalc(Q,qt,y);

    for(unsigned int i = 0; i < resultsCSS.size(); ++i) {
        EXPECT_LT(fabs(resultsCSS[i] - resultsCFG[i]), 1E-8);
    }
}

/* Need to figure out how to get CxFCxF to give different results for CSS and CFG to account for the H factor
TEST_F(ResummationTest, W321) {
    EXPECT_CALL(*settingsCSS,GetSettingInt("AOrder"))
        .WillOnce(Return(3));
    EXPECT_CALL(*settingsCSS,GetSettingInt("BOrder"))
        .WillOnce(Return(2));
    EXPECT_CALL(*settingsCSS,GetSettingInt("COrder"))
        .WillOnce(Return(1));
    EXPECT_CALL(*settingsCSS,GetSettingInt("HOrder"))
        .WillOnce(Return(1));

    EXPECT_CALL(*settingsCFG,GetSettingInt("AOrder"))
        .WillOnce(Return(3));
    EXPECT_CALL(*settingsCFG,GetSettingInt("BOrder"))
        .WillOnce(Return(2));
    EXPECT_CALL(*settingsCFG,GetSettingInt("COrder"))
        .WillOnce(Return(1));
    EXPECT_CALL(*settingsCFG,GetSettingInt("HOrder"))
        .WillOnce(Return(1));

    ResumCSS = ResBos::CalculationFactory::Instance().Create("Resummation");
    ResumCFG = ResBos::CalculationFactory::Instance().Create("Resummation");
    ResumCSS -> Initialize(settingsCSS,resbos);
    ResumCFG -> Initialize(settingsCFG,resbos);

    std::vector<double> resultsCSS = ResumCSS -> GetCalc(Q,qt,y);
    std::vector<double> resultsCFG = ResumCFG -> GetCalc(Q,qt,y);

    for(unsigned int i = 0; i < resultsCSS.size(); ++i) {
        EXPECT_LT(fabs(resultsCSS[i] - resultsCFG[i])/resultsCSS[i], 1E-2);
    }
}

TEST_F(ResummationTest, W432) {
    EXPECT_CALL(*settingsCSS,GetSettingInt("AOrder"))
        .WillOnce(Return(4));
    EXPECT_CALL(*settingsCSS,GetSettingInt("BOrder"))
        .WillOnce(Return(3));
    EXPECT_CALL(*settingsCSS,GetSettingInt("COrder"))
        .WillOnce(Return(2));
    EXPECT_CALL(*settingsCSS,GetSettingInt("HOrder"))
        .WillOnce(Return(2));

    EXPECT_CALL(*settingsCFG,GetSettingInt("AOrder"))
        .WillOnce(Return(4));
    EXPECT_CALL(*settingsCFG,GetSettingInt("BOrder"))
        .WillOnce(Return(3));
    EXPECT_CALL(*settingsCFG,GetSettingInt("COrder"))
        .WillOnce(Return(2));
    EXPECT_CALL(*settingsCFG,GetSettingInt("HOrder"))
        .WillOnce(Return(2));

    ResumCSS = ResBos::CalculationFactory::Instance().Create("Resummation");
    ResumCFG = ResBos::CalculationFactory::Instance().Create("Resummation");
    ResumCSS -> Initialize(settingsCSS,resbos);
    ResumCFG -> Initialize(settingsCFG,resbos);

    std::vector<double> resultsCSS = ResumCSS -> GetCalc(Q,qt,y);
    std::vector<double> resultsCFG = ResumCFG -> GetCalc(Q,qt,y);

    for(unsigned int i = 0; i < resultsCSS.size(); ++i) {
        EXPECT_LT(fabs(resultsCSS[i] - resultsCFG[i])/resultsCSS[i], 1E-2);
    }
}*/
