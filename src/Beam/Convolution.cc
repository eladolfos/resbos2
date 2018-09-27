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
        const double A = 3.0;
        const double xMin = 1E-8;
        const double zMin = pow(xMin,1/A);
        const double dz = (1-zMin)/nX;
        double z = zMin;
        for(int i = 0; i < nX; ++i) {
            xVec.push_back(pow(z,A));
            z += dz;
        }

        const double dtt = 1.5/(double)nQ;
        const double qBase = 0.1;
        double tt = 1.0;
        for(int j = 0; j < nQ; ++j) {
            qVec.push_back(qBase*exp(exp(tt)));
            tt += dtt;
        }
    }

    // Copy constructor
    Convolution::Convolution(const Convolution& other) {
        C1f = other.C1f;
        C2f = other.C2f;
        C1P1f = other.C1P1f;
        C1P2f = other.C1P2f;
        C1P1P1f = other.C1P1P1f;
        C2P1f = other.C2P1f;
        xVec = other.xVec;
        qVec = other.qVec;
        resbos = new ResBos::ResBos(*other.resbos);
        hoppet = new Utility::Hoppet(*other.hoppet);
        pdf = new Utility::PDF(*other.pdf);
        pdfs = other.pdfs;
        COrder = other.COrder;
        scheme = other.scheme;
    }

    // Destructor
    Convolution::~Convolution() {}
    

    // Get the Convolution (conv) for a given pid, x and Q value
    // Process is passed to calculate scheme dependence
    double Convolution::GetConv(const int pid, const double x, 
                                const double Q, const Conv conv) const {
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
                                              const double Q, const Conv conv) const {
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
                CalcCf();
                break;
            case Conv::C1:
                CalcC1f();
                break;
            case Conv::C2:
                CalcC2f();
                break;
            case Conv::C1P1:
                CalcC1P1f();
                break;
            case Conv::C1P1P1:
                CalcC1P1P1f();
                break;
            case Conv::C1P2:
                CalcC1P2f();
                break;
            case Conv::C2P1:
                CalcC2P1f();
                break;
        }
    }

    using namespace std::placeholders;

    // Calculate the CxF that appears inside the b-space integration
    void Convolution::CalcCf() {
        using namespace QCD;

        std::cout << "Initializing CxF..." << std::endl;

        //Initialize the Grid2D objects
        for(int pid = -5; pid < 6; pid++) {
            Cf[pid] = new Utility::Grid2D(xVec,qVec);
        }

        //Calculate the convolutions
        for(unsigned int iX = 0; iX < nX; iX++) {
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
    }

    // Calculate Scale Variations for the resummed CxF piece
    double Convolution::ScaleVariation(int scaleOrder, int pid, double x, double mu) const {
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
            return conv*pow(alpi,2);
        }
    }

    // Convolution calculation for C1xF using FFTs
    void Convolution::CalcC1fFFT() {
        std::cout << "Initializing C1xF..." << std::endl;

        constexpr double xMin = 1E-8;
        constexpr double uMax = -log(xMin);
        constexpr double uMin = 1E-8;
        constexpr int N = 262144*2;
        constexpr double uStep = (uMax-uMin)/N;

        std::map<int,std::vector<double>> PDFMap;
//        std::vector<double> PDFqSum(N);
//        std::vector<double> C1qqVec(N), C1qgVec(N), C1gqVec(N);
        Complex* PDFComplex = utils::ComplexAlign(N);
        Complex* C1qqVec = utils::ComplexAlign(N);
        Complex* C1qgVec = utils::ComplexAlign(N);
        Complex* C1gqVec = utils::ComplexAlign(N);
        fftwpp::ImplicitConvolution C(N);

        constexpr double Q0 = 1.3;
        constexpr double QStep = 100;
        for(int iQ = 0; iQ < 1; ++iQ) {
            double Q = Q0 + iQ*QStep;
            for(int pid = -5; pid < 5; ++pid) {
                if(Q == Q0) {
                    PDFMap[pid].resize(N);
                }
//                std::fill(PDFqSum.begin(),PDFqSum.end(),0);
                for(int i = 0; i < N; ++i) {
                    double u = uMin + i*uStep;
                    C1qqVec[i] = C1qq(exp(-u));
                    C1gqVec[i] = C1qg(exp(-u));
                    C1qgVec[i] = C1gq(exp(-u));
                    PDFComplex[i] = pdf -> Apdf(pid,exp(-u),Q);
//                    if(pid != 0) PDFqSum[i] += PDFMap[pid][i];
                }

                C.convolve(C1qqVec,PDFComplex);

                for(int i = 0; i < N; ++i) {
                    double u = uMin + i*uStep;
                    PDFMap[pid][i] = PDFComplex->real()*uStep;
                }
            }

//            for(int pid = -5; pid < 5; ++pid) {
//                std::vector<double> result;
//                if(pid == 0)  result = fft -> Convolve(C1qgVec,PDFqSum);
//                else {
//                    std::vector<double> tmp = fft -> Convolve(C1gqVec,PDFMap[0]);
//                    std::vector<double> result = fft -> Convolve(C1qqVec,PDFMap[pid]);
//                    for(int i = 0; i < N; ++i) {
//                            std::cout << exp(-(uMin+i*uStep)) << ", " << result[i] << std::endl;
//                        result[i] += tmp[i];
//                    }
//                    throw std::runtime_error("test");
//                }
//            }
        }
//        u = uMin;
//        for(int i = 0; i < N; ++i) {
//            std::cout << u << "\t" << vecC1xF[i] << std::endl;
//            u += uMin;
//        }
    }

    double Convolution::C1qq(const double& x) {
        return 0.5*QCD::CF*(1-x);
    }

    double Convolution::C1qg(const double& x) {
        return 0.5*QCD::CF*x;
    }

    double Convolution::C1gq(const double& x) {
        return 0.5*x*(1-x);
    }

    // Convolution calculation for C1xF
    void Convolution::CalcC1f() {
        std::cout << "Initializing C1xF..." << std::endl;
        auto fp = std::bind(&Convolution::ParallelC1, this, _1, _2, 0, _3);
        C1f = Parallel(fp);
    }

    // Convolution calculation for C2xF
    void Convolution::CalcC2f() {
        std::cout << "Initializing C2xF..." << std::endl;
        auto fp = std::bind(&Convolution::ParallelC2, this, _1, _2, 0, _3);
        C2f = Parallel(fp);
    }

    // Convolution calculation for C1xP1xF
    void Convolution::CalcC1P1f() {
        std::cout << "Initializing C1P1xF..." << std::endl;
        auto fp = std::bind(&Convolution::ParallelC1, this, _1, _2, 1, _3);
        C1P1f = Parallel(fp);
    }

    // Convolution calculation for C1xP2xF
    void Convolution::CalcC1P2f() {
        std::cout << "Initializing C1P2xF..." << std::endl;
        auto fp = std::bind(&Convolution::ParallelC1, this, _1, _2, 2, _3);
        C1P2f = Parallel(fp);
    }

    // Convolution calculation for C1xP1xP1xF
    void Convolution::CalcC1P1P1f() {
        std::cout << "Initializing C1P1P1xF..." << std::endl;
        auto fp = std::bind(&Convolution::ParallelC1, this, _1, _2, 11, _3);
        C1P1P1f = Parallel(fp);
    }

    // Convolution calculation for C2xP1xF
    void Convolution::CalcC2P1f() {
        std::cout << "Initializing C2P1xF..." << std::endl;
        auto fp = std::bind(&Convolution::ParallelC2, this, _1, _2, 1, _3);
        C2P1f = Parallel(fp);
    }

    ConvGrid Convolution::Parallel(std::function<void(int,ConvGrid,std::thread::id)> func) const {
        // Initialize the Grid2D objects
        ConvGrid localConv;
        for(int pid = -5; pid < 6; pid++) {
            Utility::Grid2D* g = new Utility::Grid2D(xVec,qVec);
            localConv[pid] = g;
        }

        // Fill the Grid2d objects
        std::vector<std::shared_future<void>> futures;
        for(int iQ = 0; iQ < nQ; iQ++) {
            futures.emplace_back(
                    pool->enqueue([this,iQ,func,localConv] {
                        func(iQ,localConv,std::this_thread::get_id());
                        })
                    );
        }
        // Wait for all the threads to finish their calculations
        WaitAll(futures);
        return localConv;
    }

    // Calculate all C1x... in parallel
    void Convolution::ParallelC1(int iQ, ConvGrid g, int mode, std::thread::id id) {
        auto fp = std::bind(&Convolution::C1Conv, this, _1, _2, _3, mode, _4);
        ConvolveWrapper(iQ,g,id,fp);
    }

    // Calculate all C2x... in parallel
    void Convolution::ParallelC2(int iQ, ConvGrid g, int mode, std::thread::id id) {
        auto fp = std::bind(&Convolution::C2Conv, this, _1, _2, _3, mode, _4);
        ConvolveWrapper(iQ,g,id,fp);
    }

    // Wrapper around the convolution functions to make them all use the same piece of code
    void Convolution::ConvolveWrapper(int iQ, ConvGrid g, std::thread::id id,
            std::function<double(int,double,double,std::thread::id)> func) {
        double mu = g.at(1) -> GetY(iQ);
        int nf = pdfs[id] -> NF(mu);
        for(int iX = 0; iX < nX; iX++) {
            double x = g.at(1) -> GetX(iX);
            for(int pid = 0; pid < 6; pid++) {
                if(pid > nf) {
                    g.at(pid) -> AddPoint(x,mu,0);
                    g.at(-pid) -> AddPoint(x,mu,0);
                    continue;
                }
                double conv = func(pid,x,mu,id)*x;
                g.at(pid) -> AddPoint(x,mu,conv);
                if(fabs(pid) == 1 || fabs(pid) == 2)
                    g.at(-pid) -> AddPoint(x,mu,func(-pid,x,mu,id)*x);
                else if(pid != 0) 
                    g.at(-pid) -> AddPoint(x,mu,conv);
            }
        }
    }

    // Function to preform the convolution integral
    double Convolution::Convolve(double x, std::function<double(double)> func) const {
        Utility::Integrate IntFp(func);
        return IntFp.DEIntegrate(x, 1.0, 1E-8, 1E-6);
    }

    // Function to calculate CxF at a given x and mu
    double Convolution::CConv(int pid, double x, double mu, std::thread::id id) const {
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
    double Convolution::C1Conv(int pid, double x, double mu, int mode, std::thread::id id) const {
        auto fp = std::bind(&Convolution::C1xF, this, pid, x, mu, _1, mode, id);
        return Convolve(x,fp);
    }

    // Function to calculate C2xF in CFG
    double Convolution::C2Conv(int pid, double x, double mu, int mode, std::thread::id id) const {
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
    double Convolution::G1Conv(int pid, double x, double mu, int mode, std::thread::id id) const {
        auto fp = std::bind(&Convolution::G1xF, this, pid, x, mu, _1, mode, id);
        return Convolve(x,fp);
    }

    // Function to calculate the terms needed for CSS
    double Convolution::SchemeDependence(int pid, double x, double mu, Conv conv) const {
        double fpdf = 0, result;
        std::map<int, double> hoppetOut;
        int mode = -1, nf;
        double H1 = resbos -> GetProcess() -> H1();
        switch(conv) {
            case Conv::C1: 
                fpdf = pdfs.at(mainThread) -> Apdf(pid,x,mu);
                return 0.5*H1*fpdf;
            case Conv::C1P1:
                hoppetOut = hoppet -> GetConvolution(x,mu,1);
                fpdf = hoppetOut[pid];
                return 0.5*H1*fpdf;
            case Conv::C1P1P1:
                hoppetOut = hoppet -> GetConvolution(x,mu,1,1);
                fpdf = hoppetOut[pid];
                return 0.5*H1*fpdf;
            case Conv::C1P2:
                hoppetOut = hoppet -> GetConvolution(x,mu,2);
                fpdf = hoppetOut[pid];
                return 0.5*H1*fpdf;
            case Conv::C2:
                fpdf = pdfs.at(mainThread) -> Apdf(pid,x,mu);
                result = 0.5*(resbos -> GetProcess() -> H2(mu) - 0.25*pow(H1,2))*fpdf;
                mode = 0;
                break;
            case Conv::C2P1:
                hoppetOut = hoppet -> GetConvolution(x,mu,1);
                fpdf = hoppetOut[pid];
                result = 0.5*(resbos -> GetProcess() -> H2(mu) - 0.25*pow(H1,2))*fpdf;
                mode = 1;
                break;
        }

        auto fp = std::bind(&Convolution::HCxF, this, pid, x, mu, _1, mode);
        return result + Convolve(x,fp);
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
    double Convolution::C2xF(int pid, double x, double mu, double z, int mode, std::thread::id id) const {
        using namespace QCD;
        using namespace Utility;
        double fpdf=0, fpdfg=0, fpdfqb=0, fpdfqp=0;
        int nfEff = pdfs.at(id) -> NF(mu);
        double y = x/z;
        if(y >= 1) return 0;

        double CxFQQ, CxFQG, CxFQQB, CxFQQP, CxFGG, CxFGQ;

        // Choose whether to convolute with PDF or with Splitting Function and PDF
        // This is done to only have to code up the convolution function once to reduce typos
        if(pid != 0) {
            if(mode == 0) {
                fpdf = pdfs.at(id) -> Apdf(pid, z, mu);
                fpdfg = pdfs.at(id) -> Apdf(0,z,mu);
                fpdfqb = pdfs.at(id) -> Apdf(-pid, z, mu);
                for(int i = -5; i < 6; i++) {
                    if(abs(i) != abs(pid) && i != 0)
                        fpdfqp += pdfs.at(id) -> Apdf(i, z, mu);
                }
            } else {
                std::map<int, double> hoppetOut = hoppet -> GetConvolution(z, mu, 1);
                fpdf = hoppetOut[pid];
                fpdfg = hoppetOut[0];
                fpdfqb = hoppetOut[-pid];
                for(int i = -5; i < 6; i++) {
                    if(abs(i) != abs(pid) && i != 0)
                        fpdfqp += hoppetOut[i];
                }
            }
            // Quark channel
            CxFQQ = CA*CF*((1.0+y*y)/(1-y)*(-xLi(3,1-y)/2.0+xLi(3,y)-xLi(2,y)*log(y)/2.0
                        -0.5*xLi(2,y)*log(1-y)-1.0/24.0*pow(log(y),3)-0.5*pow(log(1-y),2)*log(y)
                        +1.0/12.0*pi2*log(1-y)-pi2/8)+1.0/(1.0-y)*(-0.25*(11-3*y*y)*ZETA3
                        -1.0/48.0*(-y*y+12*y+11)*pow(log(y),2)-1.0/36.0*(83.0*y*y-36.0*y+29.0)
                            *log(y)+pi2*y/4.0)
                    +(1-y)*(xLi(2,y)/2.0+0.5*log(1-y)*log(y))+(y+100)/27.0+0.25*y*log(1-y));
            CxFQQ += CF*nfEff*((1.0+y*y)/(72.0*(1.0-y))*log(y)*(3.0*log(y)+10.0)
                    +(-19.0*y-37.0)/108.0);
            CxFQQ += CF*CF*((1.0+y*y)/(1.0-y)*(xLi(3,1-y)/2.0+xLi(2,y)*log(1.0-y)/2.0
                        +3.0*xLi(2,y)*log(y)/2.0+3.0/4.0*log(y)*pow(log(1.0-y),2)
                        +pow(log(y),2)*log(1-y)/4.0
                        -1.0/12.0*pi2*log(1-y))
                    +(1-y)*(-xLi(2,y)-1.5*log(1-y)*log(y)+2.0*pi2/3.0-29.0/4.0)
                    +1.0/24.0*(1+y)*pow(log(y),3)
                    +1.0/(1.0-y)*(1.0/8.0*(-2*y*y+2*y+3)*pow(log(y),2)
                        +0.25*(17*y*y-13*y+4)*log(y))-y/4.0*log(1-y));
            CxFQQ += CF*CF*((1.0+y*y)/(1.0-y)*(5*(ZETA3-xLi(3,y))/2.0));
            CxFQQ -= CF*CF/4.0*((2*pi2-18)*(1-y)-(1+y)*log(y));
            CxFQQ += CF*(1/y*(1-y)*(2*y*y-y+2)*(xLi(2,y)/6.0+1.0/6.0*log(1-y)*log(y)-pi2/36)
                    +1.0/(216*y)*(1-y)*(136*y*y-143*y+172)-1.0/48.0*(8*y*y+3*y+3)*pow(log(y),2)
                    +1.0/36.0*(32*y*y-30*y+21)*log(y)+1.0/24.0*(1+y)*pow(log(y),3));
            CxFQQ /= 2.0;
            CxFQQ *= fpdf/z;

            // Gluon channel
            CxFQG = CA*(-1.0/(12*y)*(1-y)*(11*y*y-y+2)*xLi(2,1-y)
                    +(2*y*y-2*y+1)*(xLi(3,1-y)/8-xLi(2,1-y)*log(1-y)/8
                        +pow(log(1-y),3)/48)
                    + (2*y*y+2*y+1)*(3*xLi(3,-y)/8+xLi(3,1/(1+y))/4.0
                        -xLi(2,-y)*log(y)/8-pow(log(1+y),3)/24+pow(log(y),2)*log(1+y)/16.0
                        +pi2/48*log(1+y))
                    +0.25*y*(1+y)*xLi(2,-y)+y*xLi(3,y)-0.5*y*xLi(2,1-y)*log(y)
                    -y*xLi(2,y)*log(y)-3.0/8.0*(2*y*y+1)*ZETA3-149*y*y/216.0
                    -(44*y*y-12*y+3)/96*pow(log(y),2)
                    +(68*y*y+6*pi2*y-30*y+21)/72.0*log(y)+pi2*y/24.0+43*y/48.0+43/(108*y)
                    +(2*y+1)/48.0*pow(log(y),3)-0.5*y*log(1-y)*pow(log(y),2)
                    -(1-y)/8.0*y*pow(log(1-y),2)
                    +0.25*y*(1+y)*log(1+y)*log(y)+(3-4*y)/16.0*y*log(1-y)-35.0/48.0);
            CxFQG += CF*((2*y*y-2*y+1)*(ZETA3-xLi(3,1-y)/8.0-xLi(3,y)/8.0
                        +xLi(2,1-y)*log(1-y)/8.0+xLi(2,y)*log(y)/8.0-pow(log(1-y),3)/48.0
                        +log(y)*pow(log(1-y),2)/16.0+pow(log(y),2)*log(1-y)/16.0)-3*y*y/8.0
                    -(4*y*y-2*y+1)/96.0*pow(log(y),3)+(-8*y*y+12*y+1)/64.0*pow(log(y),2)
                    +(-8*y*y+23*y+8)/32.0*log(y)+5*pi2/24.0*(1-y)*y+11*y/32.0
                    +(1-y)*y/8.0*pow(log(1-y),2)-0.25*(1-y)*y*log(1-y)*log(y)
                    -(3-4*y)*y/16.0*log(1-y)-9.0/32.0);
            CxFQG -= CF/4.0*(y*log(y)+0.5*(1-y*y)+(pi2-8)*y*(1-y));
            CxFQG *= fpdfg/z;


            // QBar channel
            CxFQQB = CF*(CF-0.5*CA)*((1+y*y)/(1+y)*(3*xLi(3,-y)/2.0+xLi(3,y)+xLi(3,1.0/(1+y))
                        -xLi(2,-y)*log(y)/2.0-xLi(2,y)*log(y)/2.0-pow(log(y),3)/24.0
                        -pow(log(1+y),3)/6.0+0.25*log(1+y)*pow(log(y),2)+pi2/12.0*log(1+y)
                        -3*ZETA3/4.0)+(1-y)*(xLi(2,y)/2.0+0.5*log(1-y)*log(y)+15.0/8.0)
                    -0.5*(1+y)*(xLi(2,-y)+log(y)*log(1+y))+pi2/24.0*(y-3)+(11*y+3)/8.0*log(y));
            CxFQQB += CF*(1.0/(12*y)*(1-y)*(2*y*y-y+2)*(xLi(2,y)+log(1-y)*log(y)-pi2/6.0)
                    +1.0/(432*y)*(1-y)*(136*y*y-143*y+172)-(8*y*y+3*y+3)/96.0*pow(log(y),2)
                    +(32*y*y-30*y+21)/72.0*log(y)+(1+y)/48.0*pow(log(y),3));
            CxFQQB *= fpdfqb/z;

            // QPrime channel
            CxFQQP = CF*((1-y)/(12*y)*(2*y*y-y+2)*(xLi(2,y)+log(1-y)*log(y)-pi2/6)
                    +(1-y)/(432*y)*(136*y*y-143*y+172)+(1+y)/48.0*pow(log(y),3)
                    -(8*y*y+3*y+3)/96.0*pow(log(y),2)+(32*y*y-30*y+21)/72.0*log(y));
            CxFQQP *= fpdfqp/z;

            return CxFQQ + CxFQG + CxFQQB + CxFQQP;
        } else {
            if(mode == 0) {
                fpdfg = pdfs.at(id) -> Apdf(pid, z, mu);
                for(int ipid = -5; ipid < 6; ipid++) {
                    if(ipid != 0)
                        fpdf += pdfs.at(id) -> Apdf(ipid, z, mu);
                }
            } else {
                std::map<int, double> hoppetOut = hoppet -> GetConvolution(z, mu, 1);
                fpdfg = hoppetOut[pid];
                for(int ipid = -5; ipid < 6; ipid++) {
                    if(ipid != 0)
                        fpdf += hoppetOut[ipid];
                }
            }

            // Gluon Channel
            double yPlus = 1+y+y*y;
            double yMinus = 1-y+y*y;
            CxFGG = CA*CA*(pow(yPlus,2)/(y*(1+y))*(2*xLi(3,y/(1+y))-xLi(3,-y))
                    +(2-17*y-22*y*y-10*pow(y,3)-12*pow(y,4))/(2*y*(1+y))*ZETA3
                    -(5-y+5*y*y+pow(y,3)-5*pow(y,4)+pow(y,5))/(y*(1-y)*(1+y))*(xLi(3,y)-ZETA3)
                    +xLi(2,y)*log(y)/(1-y)*(3-y+3*y*y+pow(y,3)-3*pow(y,4)+pow(y,5))/(y*(1+y))
                    +pow(yPlus,2)/(y*(1+y))*(log(y)*xLi(2,-y)-1.0/3.0*pow(log(1+y),3)
                        +pi2/6*log(1+y))
                    +(1-y)/(3*y)*(11-y+11*y*y)*xLi(2,1-y)+1.0/12.0*y*log(1-y)
                    -1.0/6.0*pow(log(y),3)/(1-y)*pow(1+y-y*y,2)/(1+y)
                    +pow(log(y),2)*(pow(yMinus,2)/(2*y*(1-y))*log(1-y)
                        -pow(yPlus,2)/(2*y*(1+y))*log(1+y)+(25-11*y+44*y*y)/24.0)
                    +log(y)*(pow(yPlus,2)/(y*(1+y))*pow(log(1+y),2)
                        +pow(yMinus,2)/(2*y*(1-y))*pow(log(1-y),2)
                        -(72+773*y+149*y*y+536*y*y*y)/(72*y))
                    +517.0/27.0-449.0/(27.0*y)-380*y/27.0+835*y*y/54.0)
                +CA*nfEff*((1+y)/12*pow(log(y),2)+1.0/36.0*(13+10*y)*log(y)-y/12.0*log(1-y)
                        -83.0/54.0+121/(108*y)+55.0/54.0*y-139/108.0*y*y)
                +CF*nfEff*((1+y)/12*pow(log(y),3)+1.0/8.0*(3+y)*pow(log(y),2)
                        +3.0/2.0*(1+y)*log(y)-(1-y)/(6*y)*(1-23*y+y*y));
            CxFGG += CA*CA*((1+y)/y*log(y)+2*(1-y)/y);
            CxFGG /= 2.0;
            CxFGG *= fpdfg/z;

            // Quark Channel
            CxFGQ = CF*CF*(1.0/48.0*(2-y)*pow(log(y),3)-1.0/32.0*(3*y+4)*pow(log(y),2)
                    +5.0/16.0*(y-3)*log(y)+1.0/12.0*(1/y+y/2-1)*pow(log(1-y),3)
                    +1.0/16.0*(y+6.0/y-6)*pow(log(1-y),2)
                    +(5.0*y/8.0+2.0/y-2)*log(1-y)+5.0/8.0-13.0/16.0*y)
                +CF*nfEff*(1.0/(24*y)*(1+pow(1-y,2))*pow(log(1-y),2)+1.0/18.0*(y+5/y-5)*log(1-y)
                        -14.0/27.0+14.0/(27*y)+13.0/108.0*y)
                +CF*CA*(-(1+pow(1+y,2))/(2*y)*xLi(3,1/(1+y))+(0.5-5/(2*y)-5.0/4.0*y)*xLi(3,y)
                        -3.0/(4*y)*(1+pow(1+y,2))*xLi(3,-y)+(2-11/(6*y)-y/2+y*y/3
                            +(-0.5+3/(2*y)+3*y/4)*log(y))*xLi(2,y)
                        +(y/4.0+(1+pow(1+y,2))/(4*y)*log(y))*xLi(2,-y)
                        +(1+pow(1+y,2))/(12*y)*pow(log(1+y),3)-1.0/(24*y)*((1+pow(1+y,2))
                            *(3*pow(log(y),2)+pi2)-6*y*y*log(y))*log(1+y)
                        -(1+pow(1-y,2))/(24*y)*pow(log(1-y),3)+1/(48*y)*(6*(1+pow(1-y,2))*log(y)
                            -5*y*y-22*(1-y))*pow(log(1-y),2)
                        +1.0/(72*y)*(-152+152*y-43*y*y+6*(-22+24*y-9*y*y+4*y*y*y)*log(y)
                            +9*(1+pow(1-y,2))*pow(log(y),2))*log(1-y)
                        -1.0/12.0*(1+y/2)*pow(log(y),3)+1.0/48.0*(36+9*y+8*y*y)*pow(log(y),2)
                        +(-107/24.0-1/y+y/12-11.0/9.0*y*y)*log(y)
                        +1.0/y*(4*ZETA3-503.0/54.0+11.0/36.0*pi2)+1007.0/108.0-pi2/3.0-5.0/2.0*ZETA3
                        +y*(pi2/3.0+2*ZETA3-133.0/108.0)+y*y*(38.0/27.0-pi2/18.0)); 
            CxFGQ += CF*CF*3.0/4.0*y+CF*CA/y*((1+y)*log(y)+2*(1-y)-(5+pi2)/4.0*y*y); 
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
