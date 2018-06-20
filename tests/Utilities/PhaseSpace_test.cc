#include "PhaseSpace_test.hh"
#include "ResBos/FourVector.hh"

using ::testing::Return;
using ::testing::_;
using ::testing::Values;

TEST_P(PhaseSpaceTest, PhaseGenMassless) {
    PhaseSpace ps();

    // Parameters
    const int nParticles = GetParam();
    const std::vector<FourVector> particles(nParticles);
    const std::vector<double> masses(nParticles,0);
    std::vector<double> randNum;

    // Set parameters in Phase Space Generator
    ps.SetRandomGenerator(rand);
    ps.SetECM(8000);
    ps.SetNPrimaryPart(nParticles);
    ps.SetMass(masses);

    EXPECT_CALL(rand,Get())
        .WillRepeatedly(Return(0.5));

    // Set random numbers
    randNum.push_back(rand.Get());
    randNum.push_back(rand.Get());
    randNum.push_back(rand.Get());
    randNum.push_back(rand.Get());
    for(int i = 1; i < nParticles-1; i++) {
        randNum.push_back(rand.Get());
        randNum.push_back(rand.Get());
        randNum.push_back(rand.Get());
    }

}

/*
TEST_P(PhaseSpaceTest, PhaseGenMassive) {
    PhaseSpace ps();

    ps.SetRandomGenerator(rand);
    ps.SetECM(8000);
    ps.SetNPrimaryPart(GetParam());

    EXPECT_CALL(rand,)
        .Times()
        .WillRepeatedly(Return());

}

TEST_F(PhaseSpaceTest, PhaseSpace3) {

}

TEST_F(PhaseSpaceTest, x2Phase) {

}

TEST_F(PhaseSpaceTest, Wresph) {

}*/

INSTANTIATE_TEST_CASE_P(NParticlePhaseGen,PhaseSpaceTest,Range(2,11));
