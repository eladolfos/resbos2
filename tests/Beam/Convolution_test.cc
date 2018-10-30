#include "gtest/gtest.h"
#include "Convolution_test.hh"
#include "ResBos/Utility.hh"
#include "ResBos/ThreadPool.hh"

#include <memory>

using ::testing::Return;
using ::testing::_;
using ::testing::ReturnArg;
using ::testing::Invoke;

double C1CFGInt_q(double x) {
    return 1.0/6.0*(4-7*x+3*x*x+x*log(x));
}

double C1CFGInt_g(double x) {
    return -QCD::CF/2.0*x*log(x)*10;
}

double PlusFunc(double x) {
    return 1.0-x+x*log((1-x)/x);
}

double G1Int(double x) {
    return 4.0/3.0*(-1.0+1.0/(2.0*x)+0.5*x)*10+3.0*(-1.0+1.0/(2.0*x)+0.5*x);
}

const std::vector<double> C2qqMathematica = {1.012587854187173E8,
    1.012489249305247E7,1.011874493692432E6,
    100835.3905535625,9904.63119327473,
    914.190964552892,66.36621529449551,
    0.3219166671836787};

double C2CFGInt_q(double x) {
    using namespace QCD;
    return C2qqMathematica[8+(int)log10(x)] 
        + 0.5*((7.0*ZETA3/2.0-101.0/27.0)*CA*CF+14.0/27.0*CF*5)*PlusFunc(x);
}

const std::vector<double> C2ggMathematica = {4.230937896835231E8,
    4.232102920379431E7,4.239488720217416E6,
    428266.3445760571,45070.31479390583,
    5471.212160612752,830.17612917693,
    101.085049806342};

double C2CFGInt_g(double x) {
    using namespace QCD;
    return C2ggMathematica[8+(int)log10(x)]
        + ((-101.0/27.0+7.0/2.0*ZETA3)*CA*CA+14.0/27.0*CA*5)*PlusFunc(x);
}

std::map<int,double> MakeMap(double x, double y, int i, int j, int k) {
    std::map<int,double> map({
                {-5,x},
                {-4,x},
                {-3,x},
                {-2,x},
                {-1,x},
                {0,x},
                {1,x},
                {2,x},
                {3,x},
                {4,x},
                {5,x}
        });

    return map;
}

TEST_F(ConvolutionTest, CopyCtor) {
    double x = pow(10,-3);
    MockResBos resbos;
    IO::MockSettings settings;
    MockPDF pdf2;
    MockHoppet hoppet;

    Beam::Convolution conv(&resbos,&pdf2,&hoppet,false);
    Beam::Convolution conv2(conv);

    EXPECT_LT(fabs(conv.GetConv(1,x,91.18,Conv::C1)-conv2.GetConv(1,x,91.18,Conv::C1)),1E-8);

    EXPECT_LT(fabs(conv.GetConv(0,x,91.18,Conv::C1)-conv2.GetConv(0,x,91.18,Conv::C1)),1E-8);
}

TEST_P(ConvolutionTest, GetConvC1) {
    double x = pow(10,GetParam());

    MockResBos resbos;
    MockPDF pdf;
    MockHoppet hoppet;

    Beam::Convolution conv(&resbos,&pdf,&hoppet,false);

    std::map<std::thread::id,Utility::PDF*> pdfs;
    pdfs[std::this_thread::get_id()] = &pdf;
    conv.SetPDFs(pdfs);

    EXPECT_LT(fabs(conv.GetConv(1,x,91.18,Conv::C1)-C1CFGInt_q(x)),1E-8);

    EXPECT_LT(fabs(conv.GetConv(0,x,91.18,Conv::C1)-C1CFGInt_g(x)),1E-8);
}

//TEST_P(ConvolutionTest, GetConvC2CFG) {
//    double x = pow(10,GetParam());
//
//    MockResBos resbos;
//    MockPDF pdf;
//    MockHoppet hoppet;
//
//    Beam::Convolution conv(&resbos,&pdf,&hoppet,false);
//
//    std::map<std::thread::id,Utility::PDF*> pdfs;
//    pdfs[std::this_thread::get_id()] = &pdf;
//    conv.SetPDFs(pdfs);
//
//    EXPECT_LT(fabs((conv.GetConv(1,x,91.18,Conv::C2)-C2CFGInt_q(x))/C2CFGInt_q(x)),1E-8);
//
//    EXPECT_LT(fabs((conv.GetConv(0,x,91.18,Conv::C2)-C2CFGInt_g(x))/C2CFGInt_g(x)),1E-7);
//}

TEST_P(ConvolutionTest, GetConvG1) {
    double x = pow(10,GetParam());

    MockResBos resbos;
    MockPDF pdf;
    MockHoppet hoppet;

    Beam::Convolution conv(&resbos,&pdf,&hoppet,false);

    std::map<std::thread::id,Utility::PDF*> pdfs;
    pdfs[std::this_thread::get_id()] = &pdf;
    conv.SetPDFs(pdfs);

    EXPECT_LT(fabs(conv.GetConv(0,x,91.18,Conv::G1)-G1Int(x)),1E-6);
}

//TEST_F(ConvolutionTest, GridGenerationC1) {
//    MockResBos resbos;
//    MockPDF pdf, *pdf2 = new MockPDF;
//    MockHoppet hoppet;
//
//    Beam::Convolution conv(&resbos,pdf2,&hoppet);
//
//    std::map<std::thread::id,Utility::PDF*> pdfs;
//    unsigned int nThreads = std::thread::hardware_concurrency();
//    pool = new ThreadPool(nThreads);
//    pool -> GetIDs();
//    for(int i = 0; i < nThreads; ++i) {
//        pdfs[pool->GetID(i)] = new MockPDF();
//    }
//    pdfs[std::this_thread::get_id()] = &pdf;
//    conv.SetPDFs(pdfs);
//    
//    conv.GenerateGrid(pdfs,&hoppet,Conv::C1);
//    EXPECT_LT(fabs(conv.GetConv(1,1E-5,91.18,Conv::C1)-C1CFGInt_q(1E-5)),1E-8);
//}

INSTANTIATE_TEST_CASE_P(ConvolutionTestXCheck,ConvolutionTest,::testing::Range(-8.0,0.0));
