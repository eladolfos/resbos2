#include <sys/types.h>
#include <sys/stat.h>
#include <unistd.h>
#include <fstream>

#include "ResBos/Calculation.hh"
#include "ResBos/Convolution.hh"
#include "ResBos/Grid2D.hh"
#include "ResBos/HoppetInterface.hh"
#include "ResBos/Pdf.hh"
#include "ResBos/Process.hh"
#include "ResBos/ResBos.hh"
#include "ResBos/ThreadPool.hh"
#include "ResBos/Utility.hh"

#ifdef DEBUG
#define LOGGING_LEVEL_1
#endif

#include "ResBos/Logger.hh"

// Store information about the ThreadPool
ThreadPool *pool;

namespace Beam {
    // Convolution class constructor
    Convolution::Convolution(ResBos::ResBos *resbos_, Utility::PDF* pdf_, 
            Utility::Hoppet* hoppet_,
            const bool gridGen_, const int COrder_, const Scheme scheme_,
            const double C1_, const double C2_, const double C3_) :
        gridGen(gridGen_), COrder(COrder_),
        scheme(scheme_) {

            // Initialize class objects
            resbos = resbos_; 
            pdf = pdf_;
            hoppet = hoppet_;

            // Initialize C values for scale dependence
            C1 = C1_*QCD::B0;
            C2 = C2_;
            C3 = C3_*QCD::B0;

            // Initialize the vectors for the grids in x and Q space
            for(int i = 0; i < N; ++i) {
                xVec.push_back(exp(-uMin-i*uStep));
                //                C2qqVals[3].push_back(C2qq(xVec.back(),3));
                //                C2qqVals[4].push_back(C2qq(xVec.back(),4));
                //                C2qqVals[5].push_back(C2qq(xVec.back(),5));
                //                C2qgVals.push_back(C2qg(xVec.back()));
                //                C2qqbVals.push_back(C2qqb(xVec.back()));
                //                C2qqpVals.push_back(C2qqp(xVec.back()));
            }

            for(int j = 0; j < nQ; ++j) {
                qVec.push_back(qBase*exp(exp(t0+j*dtt)));
            }
        }

    // Destructor
    Convolution::~Convolution() {}


    // Get the Convolution (conv) for a given pid, x and Q value
    // Process is passed to calculate scheme dependence
    double Convolution::GetConv(const int pid, const double x, 
            const double Q, const Conv conv) {
        double schemeDep = 0;
        switch(conv) {
            case Conv::C:
                if(gridGen) return Cf.at(pid) -> Interpolate(x,Q)/x;
                return CConv(pid, x, Q);
            case Conv::C1:
                if(scheme == Scheme::CSS) schemeDep = SchemeDependence(pid,x,Q,Conv::C1);
                if(gridGen) return C1f.at(pid) -> Interpolate(x,Q)/x+schemeDep;
                return C1Conv(pid, x, Q);
            case Conv::C2:
                if(scheme == Scheme::CSS) schemeDep = SchemeDependence(pid,x,Q,Conv::C2);
                if(gridGen) return C2f.at(pid) -> Interpolate(x,Q)/x+schemeDep;
                return C2Conv(pid, x, Q);
            case Conv::C1P1:
                if(scheme == Scheme::CSS) schemeDep = SchemeDependence(pid,x,Q,Conv::C1P1);
                if(gridGen) return C1P1f.at(pid) -> Interpolate(x,Q)/x+schemeDep;
                return C1Conv(pid, x, Q, 1);
            case Conv::C1P1P1:
                if(scheme == Scheme::CSS) schemeDep = SchemeDependence(pid,x,Q,Conv::C1P1P1);
                if(gridGen) return C1P1P1f.at(pid) -> Interpolate(x,Q)/x+schemeDep;
                return C1Conv(pid, x, Q, 11);
            case Conv::C1P2:
                if(scheme == Scheme::CSS) schemeDep = SchemeDependence(pid,x,Q,Conv::C1P2);
                if(gridGen) return C1P2f.at(pid) -> Interpolate(x,Q)/x+schemeDep;
                return C1Conv(pid, x, Q, 2);
            case Conv::C2P1:
                if(scheme == Scheme::CSS) schemeDep = SchemeDependence(pid,x,Q,Conv::C2P1);
                if(gridGen) return C2P1f.at(pid) -> Interpolate(x,Q)/x+schemeDep;
                return C2Conv(pid, x, Q, 1);
            case Conv::G1:
                if(gridGen) G1f.at(pid) -> Interpolate(x,Q)/x;
                return G1Conv(pid,x,Q);
            case Conv::G1P1:
                if(gridGen) G1P1f.at(pid) -> Interpolate(x,Q)/x;
                return G1Conv(pid,x,Q,1);
        }
    }

    // Get the Convolution (conv) for a given pid, x and Q value
    // Process is passed to calculate scheme dependence
    std::map<int,double> Convolution::GetConv(const double x, 
            const double Q, const Conv conv) {
        std::map<int,double> result;
        for(int i = -5; i < 6; ++i) {
            result[i] = GetConv(i,x,Q,conv);
        }

        return result;
    }

    // Helper function to generate Convolution grids
    void Convolution::GenerateGrid(PDFThreads pdfs_, Utility::Hoppet *hoppet_, Conv conv){
        pdf = pdfs_[mainThread];
        pdfs = pdfs_;
        hoppet = hoppet_;

        GenerateGrid(conv);
    }

    // Calculate the requested convolution
    void Convolution::GenerateGrid(Conv conv) {
        if(hoppet==NULL) 
            throw std::runtime_error("Convolution: Called grid generation without first setting Hoppet");
        if(pdf==NULL) 
            throw std::runtime_error("Convolution: Called grid generation without first setting PDF");
        for(auto pdfi : pdfs)
            if(pdfi.second==NULL) 
                throw std::runtime_error("Convolution: Called grid generation without first setting threaded PDFs");

        switch(conv) {
            case Conv::C:
                CalcCGrid();
                break;
            case Conv::C1:
                C1f = CalcC1Grid();
                break;
            case Conv::C2:
                C2f = CalcC2Grid();
                break;
            case Conv::C1P1:
                C1P1f = CalcC1Grid(1);
                break;
            case Conv::C1P1P1:
                C1P1P1f = CalcC1Grid(11);
                break;
            case Conv::C1P2:
                C1P2f = CalcC1Grid(2);
                break;
            case Conv::C2P1:
                C2P1f = CalcC2Grid(1);
                break;
        }
    }

    using namespace std::placeholders;

    // Calculate the CxF that appears inside the b-space integration
    void Convolution::CalcCGrid() {
        using namespace QCD;

        std::cout << "Initializing CxF..." << std::flush;
        LOG("Begin initializing CxF");

        //Initialize the Grid2D objects
        for(int pid = -5; pid < 6; pid++) {
            Cf[pid] = new Utility::Grid2D(xVec,qVec);
        }

        //Calculate the convolutions
        for(unsigned int iX = 0; iX < N; iX++) {
            const double x = Cf.at(1) -> GetX(iX);
            for(unsigned int iQ = 0; iQ < nQ; iQ++) {
                const double mu = Cf.at(1) -> GetY(iQ);
                const int nf = pdf -> NF(mu);
                for(int pid = 0; pid < 6; pid++) {
                    if(pid > nf) {
                        Cf.at(pid) -> AddPoint(x,mu,0);
                        Cf.at(-pid) -> AddPoint(x,mu,0);
                        continue;
                    }
                    const double fpdf = pdf -> Apdf(pid,x,mu);
                    double conv = fpdf*x;
                    const double alpi = pdf->Alpi(mu);
                    if(COrder>0) {
                        conv += alpi*GetConv(pid,x,mu,Conv::C1)*x;
                        conv += ScaleVariation(1,pid,x,mu)*x;
                        if(COrder>1) {
                            conv += pow(alpi,2)*GetConv(pid,x,mu,Conv::C2)*x;
                            conv += ScaleVariation(2,pid,x,mu)*x;
                        }
                    }
                    Cf.at(pid) -> AddPoint(x,mu,conv);
                    if(fabs(pid) == 1 || fabs(pid) == 2) {
                        double fpdf2 = pdf -> Apdf(-pid,x,mu);
                        double conv2 = fpdf2*x;
                        if(COrder>0) {
                            conv2 += alpi*GetConv(-pid,x,mu,Conv::C1)*x;
                            conv2 += ScaleVariation(1,-pid,x,mu)*x;
                            if(COrder>1) {
                                conv2 +=pow(alpi,2)*GetConv(-pid,x,mu,Conv::C2)*x;
                                conv2 += ScaleVariation(2,-pid,x,mu)*x;
                            }
                        }
                        Cf.at(-pid) -> AddPoint(x,mu,conv2);
                    } else if(pid != 0) {
                        Cf.at(-pid) -> AddPoint(x,mu,conv);
                    }
                }
            }
        }
        std::cout << " done" << std::endl;
        LOG("Finished generating CxF grid");
    }

    // Calculate Scale Variations for the resummed CxF piece
    double Convolution::ScaleVariation(int scaleOrder, int pid, double x, double mu) {
        using namespace QCD;
        double conv=0;
        static double fpdf, logB0C2C1, A1c, B1c, alpi; 
        static int nf; 
        if(scaleOrder==1) {
            fpdf = pdf->Apdf(pid,x,mu);
            logB0C2C1 = 2*log(B0*C2/C1);
            nf = pdf -> NF(mu);
            A1c = resbos -> GetCalculation() -> GetA1();
            B1c = resbos -> GetCalculation() -> GetB1(nf);
            alpi = pdf->Alpi(mu);
            if(C2*B0 != C1) {
                int nf = pdf -> NF(mu);
                conv += (-1.0/4.0*A1c*pow(logB0C2C1,2)
                        +0.5*B1c*logB0C2C1)*fpdf;
            }
            if(C3 != B0) {
                std::map<int,double> hoppetOut = hoppet->GetConvolution(x,mu,1);
                conv -= hoppetOut[pid]*log(C3/B0);
            }
            LOG_DEBUG("Scale Variation: C1 = " + std::to_string(C1) + ", C2 = " + std::to_string(C2) + ", C3 = " + std::to_string(C3));
            LOG_DEBUG("Scale Variation: x = " + std::to_string(x) + ", pid = " + std::to_string(pid) + ", mu = " + std::to_string(mu));
            LOG_DEBUG("Scale Variation: result(alphas) = " + std::to_string(conv*alpi));
            return conv*alpi;
        } else if(scaleOrder==2) {
            static double A2c, B2c, logC3B0, C1Val, H1;
            if(C2*B0 != C1) {
                A2c = resbos -> GetCalculation() -> GetA2(nf);
                B2c = resbos -> GetCalculation() -> GetB2(nf);
                logC3B0 = 2*log(C3/B0);
                H1 = resbos -> GetProcess() -> H1();
                C1Val = C1Conv(pid,x,mu)+0.5*H1*fpdf;
                conv += (-1.0/4.0*beta0(nf)*A1c*pow(logB0C2C1,2)*logC3B0
                        + 0.5*beta0(nf)*B1c*logB0C2C1*logC3B0+1.0/32.0*pow(A1c,2)*pow(logB0C2C1,4)
                        - 1.0/12.0*beta0(nf)*A1c*pow(logB0C2C1,3)-1.0/8.0*A1c*B1c*pow(logB0C2C1,3)
                        + 0.5*B2c*logB0C2C1-0.25*A2c*pow(logB0C2C1,2)+1.0/8.0*pow(B1c*logB0C2C1,2)
                        + 0.25*beta0(nf)*B1c*pow(logB0C2C1,2))*fpdf
                    + (0.5*B1c*logB0C2C1-0.25*A1c*pow(logB0C2C1,2))*C1Val;
            }
            if(C3 != B0) {
                std::map<int,double> P1f = hoppet->GetConvolution(x,mu,1);
                std::map<int,double> P1P1f = hoppet->GetConvolution(x,mu,1,1);
                std::map<int,double> P2f = hoppet->GetConvolution(x,mu,2);
                double C1Val = C1Conv(pid,x,mu)+0.5*H1*fpdf;
                double C1P1Val = C1Conv(pid,x,mu,1)+0.5*H1*P1f[pid];
                conv += (beta0(nf)*C1Val-0.5*C1P1Val-0.25*P2f[pid])*logC3B0
                    + 1.0/8.0*P1P1f[pid]*pow(logC3B0,2)-0.25*B1c*P1f[pid]*logB0C2C1*logC3B0
                    + 1.0/8.0*A1c*P1f[pid]*pow(logB0C2C1,2)*logC3B0-beta0(nf)/4*P1f[pid]*pow(logC3B0,2);
            }
            LOG_DEBUG("Scale Variation: C1 = " + std::to_string(C1) + ", C2 = " + std::to_string(C2) + ", C3 = " + std::to_string(C3));
            LOG_DEBUG("Scale Variation: x = " + std::to_string(x) + ", pid = " + std::to_string(pid) + ", mu = " + std::to_string(mu));
            LOG_DEBUG("Scale Variation: result(alphas^2) = " + std::to_string(conv*pow(alpi,2)));
            return conv*pow(alpi,2);
        }
    }

    // Convolution calculation for C1xF using FFTs
    std::map<int,Utility::Grid2D*> Convolution::CalcC1Grid(int mode) {
        switch(mode) {
            case 0:
                std::cout << "Initializing C1xF... ";
                LOG("Begin initializing C1xF");
                break;
            case 1:
                std::cout << "Initializing C1xP1xF... ";
                LOG("Begin initializing C1xP1xF");
                break;
            case 2:
                std::cout << "Initializing C1xP2xF... ";
                LOG("Begin initializing C1xP2xF");
                break;
            case 11:
                std::cout << "Initializing C1xP1xP1xF... ";
                LOG("Begin initializing C1xP1xP1xF");
                break;
        }
        std::cout << std::flush;

        std::map<int,Utility::Grid2D*> PDFMap;
        for(int pid=-5; pid<=5; ++pid) {
            PDFMap[pid] = new Utility::Grid2D(qVec,xVec);
        }

//        fftwpp::ImplicitConvolution C(N);
//
//        std::map<int,Complex*> PDFComplex1;
//        std::map<int,Complex*> PDFComplex2;
//        for(int pid = 0; pid <= 5; ++pid) {
//            PDFComplex1[pid] = utils::ComplexAlign(N);
//            PDFComplex2[pid] = utils::ComplexAlign(N);
//            if(pid != 0) {
//                PDFComplex1[-pid] = utils::ComplexAlign(N);
//                PDFComplex2[-pid] = utils::ComplexAlign(N);
//            }
//        }
//
//        for(unsigned int iQ = 0; iQ < nQ; ++iQ) {
//            Complex* C1qqVecPos = utils::ComplexAlign(N);
//            Complex* C1qqVecNeg = utils::ComplexAlign(N);
//            Complex* C1gqVecPos = utils::ComplexAlign(N);
//            Complex* C1gqVecNeg = utils::ComplexAlign(N);
//            Complex* C1qgVec = utils::ComplexAlign(N);
//
//            auto t1 = std::chrono::high_resolution_clock::now();
//            double Q = qVec[iQ];
//            int nf = pdf -> NF(Q);
//            for(int pid = 0; pid <= 5; ++pid) {
//                if(pid <= nf){
//                    for(int i = 0; i < N; ++i) {
//                        double x = xVec[i];
//                        C1qqVecPos[i] = C1qq(x);
//                        C1qqVecNeg[i] = C1qq(x);
//                        C1gqVecPos[i] = C1gq(x);
//                        C1gqVecNeg[i] = C1gq(x);
//                        if(mode == 0) {
//                            PDFComplex1[pid][i] = pdf -> Apdf(pid,x,Q);
//                            if(pid != 0) {
//                                PDFComplex2[pid][i] = pdf -> Apdf(pid,x,Q);
//                                PDFComplex1[-pid][i] = pdf -> Apdf(-pid,x,Q);
//                                PDFComplex2[-pid][i] = pdf -> Apdf(-pid,x,Q);
//                            } else {
//                                C1qgVec[i] = C1qg(x);
//                            }
//                        } else if(mode == 1 || mode == 2 || mode == 11) {
//                            if(pid == 0) {
//                                std::map<int, double> hoppetPDF = hoppet -> GetConvolution(x,Q,mode%10,mode/10);
//                                for(int pid2 = -5; pid2 <= 5; ++pid2) {
//                                    PDFComplex1[pid2][i] = hoppetPDF[pid2];
//                                    if(pid2 != 0) {
//                                        PDFComplex2[pid2][i] = hoppetPDF[pid2];
//                                    } else {
//                                        C1qgVec[i] = C1qg(x);
//                                    }
//                                }
//                            }
//                        } else {
//                            throw std::runtime_error("Invalid C1 convolution mode");
//                        }
//                    }
//                    auto t2 = std::chrono::high_resolution_clock::now();
//
//                    if(pid != 0) {
//                        C.convolve(PDFComplex1[pid],C1qqVecPos);
//                        C.convolve(PDFComplex1[-pid],C1qqVecNeg);
//                        C.convolve(PDFComplex2[pid],C1gqVecPos);
//                        C.convolve(PDFComplex2[-pid],C1gqVecNeg);
//                    } else {
//                        C.convolve(C1qgVec,PDFComplex1[0]);
//                    }
//
//                    auto t3 = std::chrono::high_resolution_clock::now();
//                    double xCheck = 1E-8;
//                    bool FFT = true;
//                    for(int i = N-1; i >= 0; --i) {
//                        if(pid != 0) {
//                            double x = exp(-(uMin+i*uStep));
//                            double gluon = C1qgVec[i].real()*uStep;
//                            double quark = PDFComplex1[pid][i].real()*uStep;
//                            double aquark = PDFComplex1[-pid][i].real()*uStep;
//                            double quark2 = PDFComplex2[pid][i].real()*uStep;
//                            double aquark2 = PDFComplex2[-pid][i].real()*uStep;
//
//                            if(FFT) {
//                                PDFMap[pid] -> AddPoint(iQ,i,quark+gluon);
//                                PDFMap[-pid] -> AddPoint(iQ,i,aquark+gluon);
//                                PDFMap[0] -> AddPoint(iQ,i,PDFMap[0]->FindPoint(iQ,i)+quark2+aquark2);
//                            }
//
//                            if(x > xCheck) {
//                                double test_quark = C1Conv(pid, x, Q, 0, mainThread);
//                                double test_aquark = C1Conv(-pid, x, Q, 0, mainThread);
//
//                                if(FFT) {
//                                    if(fabs(test_quark/(quark+gluon)-1)>0.005) {
//                                        std::cout << x << " " << test_quark << " " << quark+gluon << std::endl;
//                                        LOG("Accuracy not met for x = " + std::to_string(x) + " for pid = " + std::to_string(pid));
//                                        FFT = false;
//                                    } else {
//                                        xCheck += 1E-3;
//                                    }
//                                } else {
//                                    PDFMap[pid] -> AddPoint(iQ,i,test_quark);
//                                    PDFMap[-pid] -> AddPoint(iQ,i,test_aquark);
//                                }
//                            }
//                        } 
//                    }
//                } else {
//                    for(int i = N-1; i >= 0; --i) {
//                        PDFMap[pid] -> AddPoint(iQ,i,0);
//                        PDFMap[-pid] -> AddPoint(iQ,i,0);
//                    }
//                }
//            }
//            auto t4 = std::chrono::high_resolution_clock::now();
//            auto pidTime = t4-t1;
//            auto duration = std::chrono::duration<double,std::milli>(pidTime).count();
//            LOG("Total time for Q="+std::to_string(Q)+": "+std::to_string(duration)+ " ms");
//        }
        for(unsigned int iQ = 0; iQ < nQ; ++iQ) {
            auto t1 = std::chrono::high_resolution_clock::now();
            const double Q = qVec[iQ];
            const int nf = pdf -> NF(Q);
            for(int pid = 0; pid <= 5; ++pid) {
                auto t4 = std::chrono::high_resolution_clock::now();
                double xCheck = 3E-1;
                bool FFT = true;
                for(int i = N-1; i >= 0; --i) {
                    double x = exp(-(uMin+i*uStep));
                    if(pid <= nf) {
                        double test_quark = C1Conv(pid, x, Q, mode, mainThread);
                        PDFMap[pid] -> AddPoint(iQ,i,test_quark);
                        if(pid < 2) {
                            test_quark = C1Conv(-pid, x, Q, mode, mainThread);
                        }

                        PDFMap[-pid] -> AddPoint(iQ,i,test_quark);
                    } else {
                        PDFMap[pid] -> AddPoint(iQ,i,0);
                        PDFMap[-pid] -> AddPoint(iQ,i,0);
                    }
                }
            }
            auto t5 = std::chrono::high_resolution_clock::now();
            auto pidTime = t5-t1;
            auto duration = std::chrono::duration<double,std::milli>(pidTime).count();
            LOG("Total time for Q="+std::to_string(Q)+": "+std::to_string(duration)+ " ms");
        }
        switch(mode) {
            case 0:
                LOG("Finished initializing C1xF");
                break;
            case 1:
                LOG("Finished initializing C1xP1xF");
                break;
            case 2:
                LOG("Finished initializing C1xP2xF");
                break;
            case 11:
                LOG("Finished initializing C1xP1xP1xF");
                break;
        }

        std::cout << "done" << std::endl;
        return PDFMap;
    }

//    double Convolution::C1qq(const double& x) const {
//        return 0.5*QCD::CF*(1-x);
//    }
//
//    double Convolution::C1gq(const double& x) const {
//        return 0.5*QCD::CF*x;
//    }
//
//    double Convolution::C1qg(const double& x) const {
//        return 0.5*x*(1-x);
//    }

    // Convolution calculation for C2xF using FFTs
    std::map<int, Utility::Grid2D*> Convolution::CalcC2Grid(int mode) {
        if(mode == 0) {
            std::cout << "Initializing C2xF...";
            LOG("Begin initializing C2xF");
        } else if(mode == 1) {
            std::cout << "Initializing C2xP1xF...";
            LOG("Begin initializing C2xP1xF");
        } else {
            throw std::runtime_error("Invalid convolution for C2.");
        }
        std::cout << std::flush;

        std::map<int,Utility::Grid2D*> PDFMap;
        for(int pid=-5; pid<=5; ++pid) {
            PDFMap[pid] = new Utility::Grid2D(qVec,xVec);
        }

        for(unsigned int iQ = 0; iQ < nQ; ++iQ) {
            auto t1 = std::chrono::high_resolution_clock::now();
            const double Q = qVec[iQ];
            const int nf = pdf -> NF(Q);
            for(int pid = 0; pid <= 5; ++pid) {
                auto t4 = std::chrono::high_resolution_clock::now();
                double xCheck = 3E-1;
                bool FFT = true;
                for(int i = N-1; i >= 0; --i) {
                    double x = exp(-(uMin+i*uStep));
                    if(pid <= nf) {
                        double test_quark = C2Conv(pid, x, Q, mode, mainThread);
                        PDFMap[pid] -> AddPoint(iQ,i,test_quark);
                        if(pid < 2) {
                            test_quark = C2Conv(-pid, x, Q, mode, mainThread);
                        }

                        PDFMap[-pid] -> AddPoint(iQ,i,test_quark);
                    } else {
                        PDFMap[pid] -> AddPoint(iQ,i,0);
                        PDFMap[-pid] -> AddPoint(iQ,i,0);
                    }
                }
            }
            auto t5 = std::chrono::high_resolution_clock::now();
            auto pidTime = t5-t1;
            auto duration = std::chrono::duration<double,std::milli>(pidTime).count();
            LOG("Total time for Q="+std::to_string(Q)+": "+std::to_string(duration)+ " ms");
        }
        if(mode == 0) {
            LOG("Finished initializing C2xF");
        } else if(mode == 1) {
            LOG("Finished initializing C2xP1xF");
        }

        std::cout << "done" << std::endl;
        return PDFMap;
    }

    // Function to preform the convolution integral
    double Convolution::Convolve(double x, std::function<double(double)> func) const {
        Utility::Integrate IntFp(func);
        return IntFp.DEIntegrate(x, 1.0, 1E-16, 1E-16);
    }

    // Function to calculate CxF at a given x and mu
    double Convolution::CConv(int pid, double x, double mu, std::thread::id id) {
        using namespace QCD;

        double conv = pdfs.at(id) -> Apdf(pid,x,mu);
        if(COrder>0) {
            double alpi = pdfs.at(id)->Alpi(mu);
            conv += alpi*GetConv(pid,x,mu,Conv::C1);
            conv += ScaleVariation(1,pid,x,mu);
            if(COrder>1) {
                conv += pow(alpi,2)*GetConv(pid,x,mu,Conv::C2);
                conv += ScaleVariation(2,pid,x,mu);
            }
        }

        return conv;
    }

    // Function to calculate C1xF in CFG 
    double Convolution::C1Conv(int pid, double x, double mu, int mode, std::thread::id id) {
        auto fp = std::bind(&Convolution::C1xF, this, pid, x, mu, _1, mode, id);
        return Convolve(x,fp);
    }

    // Function to calculate C2xF in CFG
    double Convolution::C2Conv(int pid, double x, double mu, int mode, std::thread::id id) {
        using namespace QCD;

        auto fp = std::bind(&Convolution::C2xF, this, pid, x, mu, _1, mode, id);
        double c = Convolve(x,fp);
        double fpdf;
        if(mode == 0) {
            fpdf = pdfs.at(id) -> Apdf(pid, x, mu);
        } else {
            std::map<int, double> hoppetOut = hoppet -> GetConvolution(x, mu, 1);
            fpdf = hoppetOut[pid];
        }
        int nf = pdfs.at(id) -> NF(mu);
        auto plusFunc = std::bind(&Convolution::SxF, this, pid, x, mu, _1, mode, id);
        if(pid != 0) {
            return c + 0.5*((7.0*ZETA3/2.0-101.0/27.0)*CA*CF+14.0/27.0*CF*nf)*(Convolve(x,plusFunc)+log(1-x)*fpdf);
        } else {
            return c + ((-101.0/27.0+7.0/2.0*ZETA3)*CA*CA+14.0/27.0*CA*nf)*(Convolve(x,plusFunc)+log(1-x)*fpdf);
        }
    }

    // Function to calculate G1xF in CFG
    double Convolution::G1Conv(int pid, double x, double mu, int mode, std::thread::id id) {
        auto fp = std::bind(&Convolution::G1xF, this, pid, x, mu, _1, mode, id);
        return Convolve(x,fp);
    }

    // Function to calculate the terms needed for CSS
    double Convolution::SchemeDependence(int pid, double x, double mu, Conv conv) const {
        double fpdf = 0, result;
        std::map<int, double> hoppetOut;
        int mode = -1, nf;
        double H1 = resbos -> GetProcess() -> H1();
        std::string name;
        switch(conv) {
            case Conv::C1: 
                fpdf = pdfs.at(mainThread) -> Apdf(pid,x,mu);
                LOG_DEBUG("Scheme Dependence C1(" + std::to_string(pid) + ", " + std::to_string(x) + ", " 
                        + std::to_string(mu) + ") = " + std::to_string(0.5*H1*fpdf));
                return 0.5*H1*fpdf;
            case Conv::C1P1:
                hoppetOut = hoppet -> GetConvolution(x,mu,1);
                fpdf = hoppetOut[pid];
                LOG_DEBUG("Scheme Dependence C1P1(" + std::to_string(pid) + ", " + std::to_string(x) + ", " 
                        + std::to_string(mu) + ") = " + std::to_string(0.5*H1*fpdf));
                return 0.5*H1*fpdf;
            case Conv::C1P1P1:
                hoppetOut = hoppet -> GetConvolution(x,mu,1,1);
                fpdf = hoppetOut[pid];
                LOG_DEBUG("Scheme Dependence C1P1P1(" + std::to_string(pid) + ", " + std::to_string(x) + ", " 
                        + std::to_string(mu) + ") = " + std::to_string(0.5*H1*fpdf));
                return 0.5*H1*fpdf;
            case Conv::C1P2:
                hoppetOut = hoppet -> GetConvolution(x,mu,2);
                fpdf = hoppetOut[pid];
                LOG_DEBUG("Scheme Dependence C1P2(" + std::to_string(pid) + ", " + std::to_string(x) + ", " 
                        + std::to_string(mu) + ") = " + std::to_string(0.5*H1*fpdf));
                return 0.5*H1*fpdf;
            case Conv::C2:
                fpdf = pdfs.at(mainThread) -> Apdf(pid,x,mu);
                result = 0.5*(resbos -> GetProcess() -> H2(mu) - 0.25*pow(H1,2))*fpdf;
                mode = 0;
                name = "C2";
                break;
            case Conv::C2P1:
                hoppetOut = hoppet -> GetConvolution(x,mu,1);
                fpdf = hoppetOut[pid];
                result = 0.5*(resbos -> GetProcess() -> H2(mu) - 0.25*pow(H1,2))*fpdf;
                mode = 1;
                name = "C2P1";
                break;
        }

        auto fp = std::bind(&Convolution::HCxF, this, pid, x, mu, _1, mode);
        result += Convolve(x,fp);
        LOG_DEBUG("Scheme Dependence" + name + "(" + std::to_string(pid) + ", " + std::to_string(x) + ", " 
                + std::to_string(mu) + ") = " + std::to_string(0.5*H1*fpdf));
        return result;
    }

    // Convolution of the pdf with the hard function
    double Convolution::HCxF(int pid, double x, double mu, double z, int mode) const {
        double y = x/z, fpdf = 0, fpdfg = 0;

        // Choose whether to convolute with PDF or with Splitting Function and PDF
        // This is done to only have to code up the convolution function once to reduce typos
        double H1 = resbos -> GetProcess() -> H1();
        if(pid != 0) {
            if(mode == 0) {
                fpdf = pdfs.at(mainThread) -> Apdf(pid,z,mu);
                fpdfg = pdfs.at(mainThread) -> Apdf(0,z,mu);
            } else {
                std::map<int, double> hoppetOut = hoppet -> GetConvolution(z, mu, 1);
                fpdf = hoppetOut[pid];
                fpdfg = hoppetOut[0];
            }
            return 0.5*H1*(0.5*QCD::CF*(1-y)*fpdf+0.5*y*(1-y)*fpdfg)/z;
        } else {
            if(mode == 0) {
                fpdfg = pdfs.at(mainThread) -> Apdf(pid,z,mu);
                for(int ipid = -5; ipid < 6; ipid++) {
                    if(ipid != 0)
                        fpdf += pdfs.at(mainThread) -> Apdf(ipid,z,mu);
                }
            } else {
                std::map<int, double> hoppetOut = hoppet -> GetConvolution(z, mu, 1);
                fpdfg = hoppetOut[pid];
                for(int ipid = -5; ipid < 6; ipid++) {
                    if(ipid != 0)
                        fpdf += hoppetOut[ipid];
                }
            }
            return 0.5*H1*0.5*QCD::CF*y*fpdf/z;
        }
    }

    // Convolution of the pdf with C1
    double Convolution::C1xF(int pid, double x, double mu, double z, int mode, std::thread::id id) const {
        double fpdf, fpdfg;
        // Choose whether to convolute with PDF or with Splitting Function and PDF
        // This is done to only have to code up the convolution function once to reduce typos
        if(pid != 0) {
            if(mode == 0) {
                fpdf = pdfs.at(id) -> Apdf(pid, z, mu);
                fpdfg = pdfs.at(id) -> Apdf(0,z,mu);
            } else {
                int j = mode/10;
                int i = mode%10;
                std::map<int, double> hoppetOut = hoppet -> GetConvolution(z, mu, i, j);
                fpdf = hoppetOut[pid];
                fpdfg = hoppetOut[0];
            }
        } else { 
            fpdf = 0;
            if(mode == 0) {
                fpdfg = pdfs.at(id) -> Apdf(pid,z,mu);
                for(int ipid = -5; ipid < 6; ipid++) {
                    if(ipid == 0) continue;
                    fpdf += pdfs.at(id) -> Apdf(ipid,z,mu);
                }
            } else {
                int j = mode/10;
                int i = mode%10;
                std::map<int, double> hoppetOut = hoppet -> GetConvolution(z, mu, i, j);
                fpdfg = hoppetOut[pid];
                for(int ipid = -5; ipid < 6; ipid++) {
                    if(ipid == 0) continue;
                    fpdf += hoppetOut[ipid];
                }
            }
        }

        double y = x/z;

        if(pid != 0) return (0.5*QCD::CF*(1-y)*fpdf+0.5*y*(1-y)*fpdfg)/z;
        else return (0.5*QCD::CF*y*fpdf)/z;
    }

    // Convolution of the pdf with C2
    double Convolution::C2xF(int pid, double x, double mu, double z, int mode, std::thread::id id) {
        using namespace QCD;
        using namespace Utility;
        double fpdf=0, fpdfg=0, fpdfqb=0, fpdfqp=0;
        int nfEff = pdfs.at(id) -> NF(mu);
        double y = x/z;
        if(y >= 1) return 0;

        #ifdef DEBUG
        static bool first = true;
        if(first) {
            first = false;
            LOG_DEBUG("NOTE: IN OUTPUT, NO NF DEPEDENCE IS INCLUDED");
        }
        #endif

        double CxFQQ, CxFQG, CxFQQB, CxFQQP, CxFGG, CxFGQ;

        // Choose whether to convolute with PDF or with Splitting Function and PDF
        // This is done to only have to code up the convolution function once to reduce typos
        if(pid != 0) {
            if(mode == 0) {
                fpdf = pdfs.at(id) -> Apdf(pid, y, mu);
                fpdfg = pdfs.at(id) -> Apdf(0,y,mu);
                fpdfqb = pdfs.at(id) -> Apdf(-pid, y, mu);
                for(int i = 1; i <= nfEff; i++) {
                    if(abs(i) != abs(pid)) {
                        fpdfqp += pdfs.at(id) -> Apdf(i, y, mu);
                        fpdfqp += pdfs.at(id) -> Apdf(-i, y, mu);
                    }
                }
            } else {
                std::map<int, double> hoppetOut = hoppet -> GetConvolution(y, mu, 1);
                fpdf = hoppetOut[pid];
                fpdfg = hoppetOut[0];
                fpdfqb = hoppetOut[-pid];
                for(int i = 1; i <= nfEff; i++) {
                    if(abs(i) != abs(pid)) {
                        fpdfqp += hoppetOut[i];
                        fpdfqp += hoppetOut[-i];
                    }
                }
            }
            // Quark channel
            if(CQQMap.find(z) == CQQMap.end() ) { 
                CxFQQ = CA*CF*((1.0+z*z)/(1-z)*(-xLi(3,1-z)/2.0+xLi(3,z)-xLi(2,z)*log(z)/2.0
                            -0.5*xLi(2,z)*log(1-z)-1.0/24.0*pow(log(z),3)-0.5*pow(log(1-z),2)*log(z)
                            +1.0/12.0*pi2*log(1-z)-pi2/8)+1.0/(1.0-z)*(-0.25*(11-3*z*z)*ZETA3
                            -1.0/48.0*(-z*z+12*z+11)*pow(log(z),2)-1.0/36.0*(83.0*z*z-36.0*z+29.0)
                            *log(z)+pi2*z/4.0)
                        +(1-z)*(xLi(2,z)/2.0+0.5*log(1-z)*log(z))+(z+100)/27.0+0.25*z*log(1-z));
                CxFQQ += CF*CF*((1.0+z*z)/(1.0-z)*(xLi(3,1-z)/2.0+xLi(2,z)*log(1.0-z)/2.0
                            +3.0*xLi(2,z)*log(z)/2.0+3.0/4.0*log(z)*pow(log(1.0-z),2)
                            +pow(log(z),2)*log(1-z)/4.0
                            -1.0/12.0*pi2*log(1-z))
                        +(1-z)*(-xLi(2,z)-1.5*log(1-z)*log(z)+2.0*pi2/3.0-29.0/4.0)
                        +1.0/24.0*(1+z)*pow(log(z),3)
                        +1.0/(1.0-z)*(1.0/8.0*(-2*z*z+2*z+3)*pow(log(z),2)
                            +0.25*(17*z*z-13*z+4)*log(z))-z/4.0*log(1-z));
                CxFQQ += CF*CF*((1.0+z*z)/(1.0-z)*(5*(ZETA3-xLi(3,z))/2.0));
                CxFQQ -= CF*CF/4.0*((2*pi2-18)*(1-z)-(1+z)*log(z));
                CxFQQ += CF*(1/z*(1-z)*(2*z*z-z+2)*(xLi(2,z)/6.0+1.0/6.0*log(1-z)*log(z)-pi2/36)
                        +1.0/(216*z)*(1-z)*(136*z*z-143*z+172)-1.0/48.0*(8*z*z+3*z+3)*pow(log(z),2)
                        +1.0/36.0*(32*z*z-30*z+21)*log(z)+1.0/24.0*(1+z)*pow(log(z),3));
                CQQMap[z] = CxFQQ;
                LOG_DEBUG("CxFQQ(" + std::to_string(z) + ") = " + std::to_string(CxFQQ));
            } else {
                CxFQQ = CQQMap[z];
            }
            CxFQQ += CF*nfEff*((1.0+z*z)/(72.0*(1.0-z))*log(z)*(3.0*log(z)+10.0)
                    + (-19.0*z-37.0)/108.0);
            CxFQQ /= 2.0;
            CxFQQ *= fpdf/z;

            // Gluon channel
            if(CQGMap.find(z) == CQGMap.end() ) { 
                CxFQG = CA*(-1.0/(12*z)*(1-z)*(11*z*z-z+2)*xLi(2,1-z)
                        +(2*z*z-2*z+1)*(xLi(3,1-z)/8-xLi(2,1-z)*log(1-z)/8
                            +pow(log(1-z),3)/48)
                        + (2*z*z+2*z+1)*(3*xLi(3,-z)/8+xLi(3,1/(1+z))/4.0
                            -xLi(2,-z)*log(z)/8-pow(log(1+z),3)/24+pow(log(z),2)*log(1+z)/16.0
                            +pi2/48*log(1+z))
                        +0.25*z*(1+z)*xLi(2,-z)+z*xLi(3,z)-0.5*z*xLi(2,1-z)*log(z)
                        -z*xLi(2,z)*log(z)-3.0/8.0*(2*z*z+1)*ZETA3-149*z*z/216.0
                        -(44*z*z-12*z+3)/96*pow(log(z),2)
                        +(68*z*z+6*pi2*z-30*z+21)/72.0*log(z)+pi2*z/24.0+43*z/48.0+43/(108*z)
                        +(2*z+1)/48.0*pow(log(z),3)-0.5*z*log(1-z)*pow(log(z),2)
                        -(1-z)/8.0*z*pow(log(1-z),2)
                        +0.25*z*(1+z)*log(1+z)*log(z)+(3-4*z)/16.0*z*log(1-z)-35.0/48.0);
                CxFQG += CF*((2*z*z-2*z+1)*(ZETA3-xLi(3,1-z)/8.0-xLi(3,z)/8.0
                            +xLi(2,1-z)*log(1-z)/8.0+xLi(2,z)*log(z)/8.0-pow(log(1-z),3)/48.0
                            +log(z)*pow(log(1-z),2)/16.0+pow(log(z),2)*log(1-z)/16.0)-3*z*z/8.0
                        -(4*z*z-2*z+1)/96.0*pow(log(z),3)+(-8*z*z+12*z+1)/64.0*pow(log(z),2)
                        +(-8*z*z+23*z+8)/32.0*log(z)+5*pi2/24.0*(1-z)*z+11*z/32.0
                        +(1-z)*z/8.0*pow(log(1-z),2)-0.25*(1-z)*z*log(1-z)*log(z)
                        -(3-4*z)*z/16.0*log(1-z)-9.0/32.0);
                CxFQG -= CF/4.0*(z*log(z)+0.5*(1-z*z)+(pi2-8)*z*(1-z));
                CQGMap[z] = CxFQG;
                LOG_DEBUG("CxFQG(" + std::to_string(z) + ") = " + std::to_string(CxFQG));
            } else {
                CxFQG = CQGMap[z];
            }
            CxFQG *= fpdfg/z;

            // QBar channel
            if(CQQBMap.find(z) == CQQBMap.end() ) { 
                CxFQQB = CF*(CF-0.5*CA)*((1+z*z)/(1+z)*(3*xLi(3,-z)/2.0+xLi(3,z)+xLi(3,1.0/(1+z))
                            -xLi(2,-z)*log(z)/2.0-xLi(2,z)*log(z)/2.0-pow(log(z),3)/24.0
                            -pow(log(1+z),3)/6.0+0.25*log(1+z)*pow(log(z),2)+pi2/12.0*log(1+z)
                            -3*ZETA3/4.0)+(1-z)*(xLi(2,z)/2.0+0.5*log(1-z)*log(z)+15.0/8.0)
                        -0.5*(1+z)*(xLi(2,-z)+log(z)*log(1+z))+pi2/24.0*(z-3)+(11*z+3)/8.0*log(z));
                CxFQQB += CF*(1.0/(12*z)*(1-z)*(2*z*z-z+2)*(xLi(2,z)+log(1-z)*log(z)-pi2/6.0)
                        +1.0/(432*z)*(1-z)*(136*z*z-143*z+172)-(8*z*z+3*z+3)/96.0*pow(log(z),2)
                        +(32*z*z-30*z+21)/72.0*log(z)+(1+z)/48.0*pow(log(z),3));
                CQQBMap[z] = CxFQQB;
                LOG_DEBUG("CxFQQB(" + std::to_string(z) + ") = " + std::to_string(CxFQQB));
            } else {
                CxFQQB = CQQBMap[z];
            }
            CxFQQB *= fpdfqb/z;

            // QPrime channel
            if(CQQPMap.find(z) == CQQPMap.end() ) { 
                CxFQQP = CF*((1-z)/(12*z)*(2*z*z-z+2)*(xLi(2,z)+log(1-z)*log(z)-pi2/6)
                        +(1-z)/(432*z)*(136*z*z-143*z+172)+(1+z)/48.0*pow(log(z),3)
                        -(8*z*z+3*z+3)/96.0*pow(log(z),2)+(32*z*z-30*z+21)/72.0*log(z));
                CQQPMap[z] = CxFQQP;
                LOG_DEBUG("CxFQQP(" + std::to_string(z) + ") = " + std::to_string(CxFQQP));
            } else {
                CxFQQP = CQQPMap[z];
            }
            CxFQQP *= fpdfqp/z;

            return CxFQQ + CxFQG + CxFQQB + CxFQQP;
        } else {
            if(mode == 0) {
                fpdfg = pdfs.at(id) -> Apdf(pid, y, mu);
                for(int ipid = 1; ipid <= nfEff; ipid++) {
                    fpdf += pdfs.at(id) -> Apdf(ipid, y, mu);
                    fpdf += pdfs.at(id) -> Apdf(-ipid, y, mu);
                }
            } else {
                std::map<int, double> hoppetOut = hoppet -> GetConvolution(y, mu, 1);
                fpdfg = hoppetOut[pid];
                for(int ipid = 1; ipid <= nfEff; ipid++) {
                    fpdf += hoppetOut[ipid];
                    fpdf += hoppetOut[-ipid];
                }
            }

            // Gluon Channel
            if(CGGMap.find(z) == CGGMap.end() ) { 
                double zPlus = 1+z+z*z;
                double zMinus = 1-z+z*z;
                CxFGG = CA*CA*(pow(zPlus,2)/(z*(1+z))*(2*xLi(3,z/(1+z))-xLi(3,-z))
                        +(2-17*z-22*z*z-10*pow(z,3)-12*pow(z,4))/(2*z*(1+z))*ZETA3
                        -(5-z+5*z*z+pow(z,3)-5*pow(z,4)+pow(z,5))/(z*(1-z)*(1+z))*(xLi(3,z)-ZETA3)
                        +xLi(2,z)*log(z)/(1-z)*(3-z+3*z*z+pow(z,3)-3*pow(z,4)+pow(z,5))/(z*(1+z))
                        +pow(zPlus,2)/(z*(1+z))*(log(z)*xLi(2,-z)-1.0/3.0*pow(log(1+z),3)
                            +pi2/6*log(1+z))
                        +(1-z)/(3*z)*(11-z+11*z*z)*xLi(2,1-z)+1.0/12.0*z*log(1-z)
                        -1.0/6.0*pow(log(z),3)/(1-z)*pow(1+z-z*z,2)/(1+z)
                        +pow(log(z),2)*(pow(zMinus,2)/(2*z*(1-z))*log(1-z)
                            -pow(zPlus,2)/(2*z*(1+z))*log(1+z)+(25-11*z+44*z*z)/24.0)
                        +log(z)*(pow(zPlus,2)/(z*(1+z))*pow(log(1+z),2)
                            +pow(zMinus,2)/(2*z*(1-z))*pow(log(1-z),2)
                            -(72+773*z+149*z*z+536*z*z*z)/(72*z))
                        +517.0/27.0-449.0/(27.0*z)-380*z/27.0+835*z*z/54.0);
                CxFGG += CA*CA*((1+z)/z*log(z)+2*(1-z)/z);
                CGGMap[z] = CxFGG;
                LOG_DEBUG("CxFGG(" + std::to_string(z) + ") = " + std::to_string(CxFGG));
            }  else {
                CxFGG = CGGMap[z];
            }
            CxFGG += CA*nfEff*((1+z)/12*pow(log(z),2)+1.0/36.0*(13+10*z)*log(z)-z/12.0*log(1-z)
                    -83.0/54.0+121/(108*z)+55.0/54.0*z-139/108.0*z*z)
                +CF*nfEff*((1+z)/12*pow(log(z),3)+1.0/8.0*(3+z)*pow(log(z),2)
                        +3.0/2.0*(1+z)*log(z)-(1-z)/(6*z)*(1-23*z+z*z));
            CxFGG /= 2.0;
            CxFGG *= fpdfg/z;

            // Quark Channel
            if(CGQMap.find(z) == CGQMap.end() ) { 
                CxFGQ = CF*CF*(1.0/48.0*(2-z)*pow(log(z),3)-1.0/32.0*(3*z+4)*pow(log(z),2)
                        +5.0/16.0*(z-3)*log(z)+1.0/12.0*(1/z+z/2-1)*pow(log(1-z),3)
                        +1.0/16.0*(z+6.0/z-6)*pow(log(1-z),2)
                        +(5.0*z/8.0+2.0/z-2)*log(1-z)+5.0/8.0-13.0/16.0*z)
                    +CF*CA*(-(1+pow(1+z,2))/(2*z)*xLi(3,1/(1+z))+(0.5-5/(2*z)-5.0/4.0*z)*xLi(3,z)
                            -3.0/(4*z)*(1+pow(1+z,2))*xLi(3,-z)+(2-11/(6*z)-z/2+z*z/3
                                +(-0.5+3/(2*z)+3*z/4)*log(z))*xLi(2,z)
                            +(z/4.0+(1+pow(1+z,2))/(4*z)*log(z))*xLi(2,-z)
                            +(1+pow(1+z,2))/(12*z)*pow(log(1+z),3)-1.0/(24*z)*((1+pow(1+z,2))
                                *(3*pow(log(z),2)+pi2)-6*z*z*log(z))*log(1+z)
                            -(1+pow(1-z,2))/(24*z)*pow(log(1-z),3)+1/(48*z)*(6*(1+pow(1-z,2))*log(z)
                                -5*z*z-22*(1-z))*pow(log(1-z),2)
                            +1.0/(72*z)*(-152+152*z-43*z*z+6*(-22+24*z-9*z*z+4*z*z*z)*log(z)
                                +9*(1+pow(1-z,2))*pow(log(z),2))*log(1-z)
                            -1.0/12.0*(1+z/2)*pow(log(z),3)+1.0/48.0*(36+9*z+8*z*z)*pow(log(z),2)
                            +(-107/24.0-1/z+z/12-11.0/9.0*z*z)*log(z)
                            +1.0/z*(4*ZETA3-503.0/54.0+11.0/36.0*pi2)+1007.0/108.0-pi2/3.0-5.0/2.0*ZETA3
                            +z*(pi2/3.0+2*ZETA3-133.0/108.0)+z*z*(38.0/27.0-pi2/18.0)); 
                CxFGQ += CF*CF*3.0/4.0*z+CF*CA/z*((1+z)*log(z)+2*(1-z)-(5+pi2)/4.0*z*z); 
                CGQMap[z] = CxFGQ;
                LOG_DEBUG("CxFGQ(" + std::to_string(z) + ") = " + std::to_string(CxFGQ));
            } else {
                CxFGQ = CGQMap[z];
            }
            CxFGQ += CF*nfEff*(1.0/(24*z)*(1+pow(1-z,2))*pow(log(1-z),2)+1.0/18.0*(z+5/z-5)*log(1-z)
                    -14.0/27.0+14.0/(27*z)+13.0/108.0*z);
            CxFGQ *= fpdf/z;

            return CxFGG+CxFGQ;
        }
    }

    // Convolution of the Plus function with the PDF
    double Convolution::SxF(int pid,double x,double mu,double z,int mode, std::thread::id id) const {
        double fpdf1, fpdf2;
        // Choose whether to convolute with PDF or with Splitting Function and PDF
        // This is done to only have to code up the convolution function once to reduce typos
        if(mode == 0) {
            fpdf1 = pdfs.at(id) -> Apdf(pid, x/z, mu);
            fpdf2 = pdfs.at(id) -> Apdf(pid, x, mu);
        } else {
            std::map<int, double> hoppetOut = hoppet -> GetConvolution(x/z, mu, 1);
            fpdf1 = hoppetOut[pid];
            hoppetOut = hoppet -> GetConvolution(x, mu, 1);
            fpdf2 = hoppetOut[pid];
        }

        return (fpdf1/z-fpdf2)/(1.0-z);
    }

    // Convolution of G1 with the PDF
    double Convolution::G1xF(int pid, double x, double mu, double z, int mode, std::thread::id id) const {
        double fpdf, fpdfg;
        // Choose whether to convolute with PDF or with Splitting Function and PDF
        // This is done to only have to code up the convolution function once to reduce typos
        fpdf = 0;
        if(mode == 0) {
            fpdfg = pdfs.at(mainThread) -> Apdf(0,z,mu);
            for(int ipid = -5; ipid < 6; ipid++) {
                if(ipid == 0) continue;
                fpdf += pdfs.at(mainThread) -> Apdf(ipid,z,mu);
            }
        } else {
            int j = mode/10;
            int i = mode%10;
            std::map<int, double> hoppetOut = hoppet -> GetConvolution(z, mu, i, j);
            fpdfg = hoppetOut[pid];
            for(int ipid = -5; ipid < 6; ipid++) {
                if(ipid == 0) continue;
                fpdf += hoppetOut[ipid];
            }
        }

        double y = x/z;

        return QCD::CF*(1-y)/y*fpdf/z+QCD::CA*(1-y)/y*fpdfg/z;
    }

    ConvGrid Convolution::GetGrid(const Conv conv) const {
        switch(conv) {
            case Conv::C1:
                return C1f;
            case Conv::C1P1:
                return C1P1f;
            case Conv::C1P1P1:
                return C1P1P1f;
            case Conv::C1P2:
                return C1P2f;
            case Conv::C2:
                return C2f;
            case Conv::C2P1:
                return C2P1f;
        }
    }
}
