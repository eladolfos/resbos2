#include "PhaseSpace_test.hh"
#include "ResBos/FourVector.hh"

using ::testing::Return;
using ::testing::_;
using ::testing::Values;

TEST_P(PhaseSpaceTest, PhaseGenMassless) {
    PhaseSpace ps;

    // Parameters
    const int nParticles = GetParam();
    particles.resize(nParticles);
    const std::vector<double> masses(nParticles,0);
    const double ECM = 8000;
    std::array<double,56> randNum;

    // Set parameters in Phase Space Generator
    ps.SetRandomGenerator(rand);
    ps.SetECM(ECM);
    ps.SetNPrimaryPart(nParticles);
    ps.SetMass(masses);

    EXPECT_CALL(*rand,Get())
        .WillRepeatedly(Return(0.5));

    // Set random numbers
    randNum[0] = rand->Get();
    randNum[1] = rand->Get();
    randNum[2] = rand->Get();
    randNum[3] = rand->Get();
    for(int i = 1; i < nParticles-1; i++) {
        randNum[3*(i-1)+4] = rand->Get();
        randNum[3*(i-1)+5] = rand->Get();
        randNum[3*(i-1)+6] = rand->Get();
    }

    double weight = ps.PhaseGen(randNum.data(), particles);
    double px = 0, py = 0, pz = 0, E = 0;
    double ExtraFac = 1;
    for(auto particle : particles) {
        px += particle.Px();
        py += particle.Py();
        pz += particle.Pz();
        E += particle.E();
    }

    EXPECT_LT(px,1E-12);
    EXPECT_LT(py,1E-12);
    EXPECT_LT(pz,1E-12);
    EXPECT_LT((E-ECM),1E-12);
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

INSTANTIATE_TEST_CASE_P(NParticlePhaseGen,PhaseSpaceTest,::testing::Range(2,15));
