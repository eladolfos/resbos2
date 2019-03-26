#ifndef RESUMMATION_TEST_HH
#define RESUMMATION_TEST_HH

#include "gmock/gmock.h"
#include "ResBos/Resummation.hh"
#include "../ResBos_test.hh"
#include "../Utilities/Settings_test.hh"
#include "../Beam/Beam_test.hh"
#include "../Process/Process_test.hh"

using ::testing::Return;
using ::testing::ReturnArg;
using ::testing::_;
using ::testing::AtLeast;
using ::testing::An;

class ResummationTest : public ::testing::Test {
    protected:
        // Set-up work for each test
        virtual void SetUp() {
            settingsCSS = new IO::MockSettings;
            EXPECT_CALL(*settingsCSS,GetSettingDouble("C1"))
                .WillOnce(Return(1.0));
            EXPECT_CALL(*settingsCSS,GetSettingDouble("C2"))
                .WillOnce(Return(1.0));
            EXPECT_CALL(*settingsCSS,GetSettingDouble("C3"))
                .WillOnce(Return(1.0));
            EXPECT_CALL(*settingsCSS,GetSettingDouble("Q0"))
                .WillOnce(Return(1.55));
            EXPECT_CALL(*settingsCSS,GetSettingDouble("bMax"))
                .WillOnce(Return(1.5));
            EXPECT_CALL(*settingsCSS,GetSettingString("g"))
                .WillOnce(Return("0.181, 0.167, 0.003"));
            EXPECT_CALL(*settingsCSS,GetSettingString("NonPert"))
                .WillOnce(Return("SIYY"));
            EXPECT_CALL(*settingsCSS,GetSettingString("Scheme"))
                .WillOnce(Return("CSS"));
            EXPECT_CALL(*settingsCSS,GetSettingBool("KinematicCorrection"))
                .WillOnce(Return(false));

            settingsCFG = new IO::MockSettings;
            EXPECT_CALL(*settingsCFG,GetSettingDouble("C1"))
                .WillOnce(Return(1.0));
            EXPECT_CALL(*settingsCFG,GetSettingDouble("C2"))
                .WillOnce(Return(1.0));
            EXPECT_CALL(*settingsCFG,GetSettingDouble("C3"))
                .WillOnce(Return(1.0));
            EXPECT_CALL(*settingsCFG,GetSettingDouble("Q0"))
                .WillOnce(Return(1.55));
            EXPECT_CALL(*settingsCFG,GetSettingDouble("bMax"))
                .WillOnce(Return(1.5));
            EXPECT_CALL(*settingsCFG,GetSettingString("g"))
                .WillOnce(Return("0.181, 0.167, 0.003"));
            EXPECT_CALL(*settingsCFG,GetSettingString("NonPert"))
                .WillOnce(Return("SIYY"));
            EXPECT_CALL(*settingsCFG,GetSettingString("Scheme"))
                .WillOnce(Return("CFG"));
            EXPECT_CALL(*settingsCFG,GetSettingBool("KinematicCorrection"))
                .WillOnce(Return(false));

            process = std::shared_ptr<MockProcess>(new MockProcess);
            EXPECT_CALL(*process,GetChannels())
                .Times(AtLeast(2))
                .WillRepeatedly(Return(1));
            EXPECT_CALL(*process,GetCoupling(_))
                .WillRepeatedly(Return(0.5));
            EXPECT_CALL(*process,GetPartons(0))
                .WillRepeatedly(Return(::ResBos::Partons({{1,-1},{3,-3},{5,-5}})));
            EXPECT_CALL(*process,GetInitState())
                .WillRepeatedly(Return(InitialState::qq));
            EXPECT_CALL(*process,CxFCxF(_,_,_,_))
                .WillRepeatedly(ReturnArg<0>());
            EXPECT_CALL(*process,H1())
                .WillRepeatedly(Return(4.0/3.0*(M_PI*M_PI-4)));
            EXPECT_CALL(*process,H2(An<int>()))
                .WillRepeatedly(Return(19.98827381748085));
            EXPECT_CALL(*process,H2(An<double>()))
                .WillRepeatedly(Return(19.98827381748085));

            beam = new MockBeam;
            EXPECT_CALL(*beam,GetQMin())
                .Times(AtLeast(2))
                .WillRepeatedly(Return(0));

            resbos = new MockResBos;
            EXPECT_CALL(*resbos,GetProcess())
                .Times(AtLeast(4))
                .WillRepeatedly(Return(process));
            EXPECT_CALL(*resbos,GetECM())
                .Times(AtLeast(2))
                .WillRepeatedly(Return(8000));
            EXPECT_CALL(*resbos,GetAlpi(_))
                .Times(AtLeast(2))
                .WillRepeatedly(Return(0.118/M_PI));
            EXPECT_CALL(*resbos,GetNF(_))
                .WillRepeatedly(Return(5));
            EXPECT_CALL(*resbos,H(0,_))
                .WillRepeatedly(Return(1));
            EXPECT_CALL(*resbos,H(1,_))
                .WillRepeatedly(Return(1+0.118/M_PI*4.0/3.0*(M_PI*M_PI-4)));
            EXPECT_CALL(*resbos,H(2,_))
                .WillRepeatedly(Return(1+0.118/M_PI*4.0/3.0*(M_PI*M_PI-4)+pow(0.118/M_PI,2)*18.5227));
            EXPECT_CALL(*resbos,GetBeams())
                .WillRepeatedly(Return(std::make_pair(beam,beam)));

        }

        // Clean-up work for each test
        virtual void TearDown() {
            delete settingsCSS;
            delete settingsCFG;
            delete resbos;
            delete beam;
        }

        const double Q = 91.18, qt = 4.3035, y = 0; 
        std::unique_ptr<ResBos::Calculation> ResumCSS, ResumCFG;
        IO::MockSettings *settingsCSS;
        IO::MockSettings *settingsCFG;
        MockResBos *resbos;
        std::shared_ptr<MockProcess> process;
        MockBeam* beam;
};

#endif

