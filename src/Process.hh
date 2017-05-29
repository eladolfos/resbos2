#ifndef PROCESS_H
#define PROCESS_H

#include <iostream>
#include <algorithm>
#include <cmath>
#include <map>
#include <tuple>
#include <utility>
#include <unordered_map>
#include <functional>
#include <vector>
#include <thread>
#include <atomic>

//For testing the C coefficients
#include <fstream>

#include "PhaseSpace.hh"
#include "Pdf.hh"
#include "Electroweak.hh"
#include "Particle.hh"
#include "TLorentzVector.h"
#include "Settings.hh"
#include "Root.hh"
#include "ThreadPool.hh"
#include "Grid2D.hh"
#include "Grid3D.hh"

#include "Grid.hh"

class Grid3D;
class OctTree;
class OctNode;
class Hoppet;

void ProgressBar(double progress);
std::vector<double> ReadInput(std::string name);

enum class PartType {
    gg,
    qq,
    qg
};

typedef std::tuple<double,double> key_sud;

struct SudHash : public std::unary_function<key_sud, std::size_t> {
    std::size_t operator()(const key_sud &k) const {
        size_t h1 = std::hash<double>()(std::get<0>(k));
        size_t h2 = std::hash<double>()(std::get<1>(k));
        return h1 ^ h2;
    }
};

struct SudEqual : public std::binary_function<key_sud, key_sud, bool> {
    bool operator()(const key_sud &v0, const key_sud &v1) const {
        return (std::get<0>(v0) == std::get<0>(v1) &&
                std::get<1>(v0) == std::get<1>(v1));
    }
};

typedef std::tuple<double,double,int,int> key_cxf;

struct CxFHash : public std::unary_function<key_cxf, std::size_t> {
    std::size_t operator()(const key_cxf &k) const {
        size_t h1 = std::hash<double>()(std::get<0>(k));
        size_t h2 = std::hash<double>()(std::get<1>(k));
        return h1 ^ h2 ^ std::get<2>(k) ^ std::get<3>(k);
    }
};

struct CxFEqual : public std::binary_function<key_cxf, key_cxf, bool> {
    bool operator()(const key_cxf &v0, const key_cxf &v1) const {
        return (std::get<0>(v0) == std::get<0>(v1) &&
                std::get<1>(v0) == std::get<1>(v1) &&
                std::get<2>(v0) == std::get<2>(v1) &&
                std::get<3>(v0) == std::get<3>(v1) );
    }
};

typedef std::unordered_map<const key_sud,double,SudHash,SudEqual> mapSud;
typedef std::unordered_map<const key_cxf,double,CxFHash,CxFEqual> mapCxF;

class Process{
    public:
        Process() : ps() {};
        Process(int nThreads) : ps(), nThreads{nThreads} {pool = new ThreadPool(nThreads);};
        void StartThreadPool(int nThreads = 0) {
            if(nThreads==0) pool = new ThreadPool(MaxThreads);
            else {
                pool = new ThreadPool(nThreads);
                this -> nThreads = nThreads;
            }
        }
        void EndThreadPool() {
            delete pool;
        }

        //Testing
        void TestQt();

        //Getters
        inline double GetECM() { return ECM;};
        inline int GetiBeam() { return beam;};
        inline TString GetProcess() { return ProcessName;};
        inline TString GetPDFInfo() { return PDFName;};
        inline int GetPDFNum() { return PDFSet;};
        inline int GetAOrder() { return A;};
        inline int GetBOrder() { return B;};
        inline int GetCOrder() { return C;};
        inline int GetHOrder() { return HOrder;};
        double GetA(int nf, double as);
        double GetB(int nf, double as);
        double GetD(int nf, double as);
        double GetM(int nf, double as);
        virtual int GetNDim() =0;
        inline ROOT::RootOutput *GetROOT() { return root;};
        inline bool GetWriteGridCxF() { return bWriteOutCxF; };
        inline bool GetReadGridCxF() { return bReadInCxF; };
        inline double GetMC() {return mc;};
        inline double GetMB() {return mb;};
        inline double GetMT() {return mt;};
        inline double GetMZ() {return mz;};
        inline double GetNb() {return nB;};
        inline int GetICFlags() {return iCFlags;}
        bool NeedC2(int lto);

        //Setters
        virtual void SetProcessType() = 0;
        inline void SetECM(double inECM) { ECM = inECM;};
        inline void SetiBeam(int iBeam) { beam = iBeam;};
        inline void SetProcess(TString name) { ProcessName = name;};
        inline void SetPDFInfo(TString name) { PDFName = name;};
        inline void SetPDFNum(int set) { PDFSet = set;};
        inline void SetScheme(std::string scheme) { this -> scheme = scheme; };
        inline void SetAOrder(int iA) { A = iA;};
        inline void SetBOrder(int iB) { B = iB;};
        inline void SetCOrder(int iC) { C = iC;};
        inline void SetHOrder(int iH) { HOrder = iH;};
        inline void SetG(double g1, double g2, double g3) {if(g.size() != 3) g.resize(3); g[0] = g1; g[1] = g2; g[2] = g3;};
        inline void SetNonPert(int i) {iNonPert = i;};
        inline void SetBMax(double b) {bMax = b;};
        inline void SetQ0(double q) {Q0 = q;};
        inline void SetFractN(double f) {fractN = f;};
        inline void SetPDF(PDF* pdfIn){pdf = pdfIn;};
        void SetPDFThreaded(Settings *s);
        void SetHoppetThreaded();
        inline void SetC1C4();
        inline void SetMz(double mz) { this -> mz = mz;};
        virtual void SetNDim() =0;
        virtual void SetCoupling(double Q) = 0;
        inline void SetROOT(ROOT::RootOutput *root) { this -> root = root;};
        inline void SetWriteRoot(bool write) { WriteRoot = write; };
        virtual inline void SetPID(std::vector<int> PID) { this -> PID = PID;};
        inline void SetWriteGridCxF(bool b) { bWriteOutCxF = b; };
        inline void SetReadGridCxF(bool b) { bReadInCxF = b; };
        void HoppetStart(); 
        void SwitchSet(int i);

        void Initialize(Settings* s);
        void InitCxFGrid();
        void InitC1xFGrid();
        void InitC1xP1xFGrid();
        void InitC1xP1xP1xFGrid();
        void InitC1xP2xFGrid();
        void InitC2xFGrid();
        void InitC2xP1xFGrid();
        void ParallelCxFGrid(int k, int iX, Grid2D* plus, Grid2D* minus, PDF* pdf, Hoppet *h);
        void ParallelC2xFGrid(int k, int iX, Grid2D* plus, Grid2D* minus, PDF *pdf);
        void ParallelC2xP1xFGrid(int k, int iX, Grid2D* plus, Grid2D* minus,Hoppet *h);
        void ParallelC1xP1xFGrid(int k, int iX, Grid2D* plus, Grid2D* minus,Hoppet *h);
        void ParallelC1xP2xFGrid(int k, int iX, Grid2D* plus, Grid2D* minus,Hoppet *h);
        void ParallelC1xP1xP1xFGrid(int k, int iX, Grid2D* plus, Grid2D* minus,Hoppet *h);
        void InitSudGrid();
        void InitCrossingGrid(Settings *settings);
        void InitGrid(std::vector<double> Q, std::vector<double> Qt, std::vector<double> y);
        void InitGrid(std::string name);
        void SaveGrid();
        void SaveGrid(std::string name);
        virtual void ABSetup();
        virtual void NonUniversal(int nf, std::map<std::string,double> &coef) {return;};
        void TestAB(std::map<std::string,double> ABCoefficients);
        double YMaximum(double q, double qT);
        double pyalem(double Q);
        virtual std::vector<double> GetRangeLow(Settings* s) {std::vector<double> x; return x;};
        virtual std::vector<double> GetRangeHigh(Settings* s) {std::vector<double> x; return x;};
        std::function<double(double*,double)> GetXSect();
        void TestConv();
        double C1xP1xF2(int pid, double x, double mu, double z);
        double C1xP1xF3(int pid, double x, double mu, double z);

        // Grid Generation and I/O
        std::vector<Grid3D*> GenerateGrid(Settings *s, int lto);
        void WriteGrid(Settings *s, std::vector<Grid3D*> grids, int lto);
        void WriteHeader(ofstream &outFile, int lto);
        void ReadGrid(Settings *s, int lto);
        void CheckHeader(ifstream &infile, Settings *s);
        std::vector<int> CheckSum(ifstream &inFile, std::string filename);
        int GetNColumns(ifstream &inFile, int headerLength);
        int GetFileLength(ifstream &inFile, int headerLength);
        int Sample(ifstream &inFile, int headerLength, int nColumns, int length, int mode);
        std::vector<Grid3D*> ReadIn(ifstream &inFile, std::vector<int> gridInfo);
        void MatchGrids(std::vector<Grid3D*> gridResum, std::vector<Grid3D*> gridAsym);
        void WriteMatched(Settings *s);
        void SetMatched(std::vector<Grid3D*> grids) {gridMatched = grids;};

        virtual double PS(double * momentum) =0;
        virtual double ME(double *args, double *wgts) =0;
        virtual double METest() =0;
        bool cuts();

        // Scheme based functions
        virtual void CheckScheme();  // Function to check if the scheme is implemented for a given process
        virtual double H1() {return 0;}; // Add here to be called in the CSS scheme pieces
        virtual double H2(const int nf) {return 0;}; // Add here to be called in the CSS scheme pieces

        // Resummation Functions for Single PDF
        virtual std::vector<double> Resum(std::vector<double> Point);
        virtual double Zjsudnpt(double z, double Q, double Qt, double x1, double x2, int mode, double Pj=0, double t=0, double u=0);
        double NonPert(double sB, double Q, double xa, double xb);
        double Sudakov(double b, double Q, double Pj=0, double t=0, double u=0);
        double SudInt(double dlmu2, double Q, double Pj=0, double t=0, double u=0);
        virtual double CxfCxf(double sB, double x1, double x2, int mode)=0;
        void LoadCxF(std::string);
        void LoadC2xF(std::string);
        void LoadC1xF(std::string);
        void LoadC2xP1xF(std::string);
        void LoadC1xP1xF(std::string);
        void LoadC1xP1xP1xF(std::string);
        void LoadC1xP2xF(std::string);
        virtual std::vector<double> CxfCxf(double sB, double x1, double x2){std::vector<double> x; return x;}
        double ResumAsy(double b, double x1, double x2, double s, double qt, int mode, double Pj=0, double t=0, double u=0);
        std::vector<double> FICIS(double b,double x1, double x2, double s, double qt, int mode, double Pj=0, double t=0, double u=0);
        double FIC(double b,double x1, double x2,double s, double qt, int mode, double Pj=0, double t=0, double u=0);
        double FIS(double b,double x1, double x2,double s, double qt, int mode, double Pj=0, double t=0, double u=0);

        // Resummation Functions for PDF Set
        std::vector<std::vector<double>> ResumSet(std::vector<double> Point);
        std::vector<double> ZjsudnptSet(double z, double Q, double Qt, double x1, double x2, int mode, double Pj=0, double t=0, double u=0);
        std::vector<double> NonPertSet(double sB, double Q, double xa, double xb);
        std::vector<double> SudakovSet(double b, double Q, double Pj=0, double t=0, double u=0);
        std::vector<double> SudIntSet(double dlmu2, double Q, double Pj=0, double t=0, double u=0);
        virtual std::vector<double> CxfCxfSet(double sB, double x1, double x2, int mode)=0;
        std::vector<double> ResumAsySet(double b, double x1, double x2, double s, double qt, int mode, double Pj=0, double t=0, double u=0);
        std::vector<std::vector<double>> FICISSet(double b,double x1, double x2, double s, double qt, int mode, double Pj=0, double t=0, double u=0);
        std::vector<double> FICSet(double b,double x1, double x2,double s, double qt, int mode, double Pj=0, double t=0, double u=0);
        std::vector<double> FISSet(double b,double x1, double x2,double s, double qt, int mode, double Pj=0, double t=0, double u=0);
        
        // Convolution Functions Single PDF
        double Conv(int pid, double x, double amu, int nf, PDF* pdf, Hoppet *h);
        double QConv(int pid, double x, double amu, int nf, PDF* pdf, Hoppet *h);
        double QConvQ(int pid, double x, double amu, int nf, PDF* pdf, Hoppet *h);
        double QConvG(int pid, double x, double amu, int nf, PDF* pdf);
        double QConvGG(int pid, double x, double amu, int nf, PDF* pdf);
        double QConvQQ(int pid, double x, double amu, int nf, PDF* pdf);
        double QConvQQP(int pid, double x, double amu, int nf, PDF* pdf);
        double GConvQ(int pid, double x, double amu, int nf, PDF* pdf);
        double GConvG(int pid, double x, double amu, int nf, PDF* pdf);
        double GConvG1Q(int pid, double x, double amu, int nf, PDF* pdf);
        double GConvG1G(int pid, double x, double amu, int nf, PDF* pdf);
        double CxF(int pid, double x, double mu, int nf, double z, PDF* pdf);
        double CxFQQ(int pid, double x, double mu, int nf, double z, PDF* pdf);
        double CxFQG(int pid, double x, double mu, int nf, double z, PDF* pdf);
        double CxPxFQQ(int pid, double x, double mu, int nf, double z, PDF* pdf);
        double CxPxFQG(int pid, double x, double mu, int nf, double z, PDF* pdf);
        double CxFGQ(int pid, double x, double mu, int nf, double z, PDF* pdf);
        double CxFGG(int pid, double x, double mu, int nf, double z, PDF* pdf);
        double CxFGG2(int pid, double x, double mu, int nf, double z, PDF* pdf);
        double CxFQQP(int pid, double x, double mu, int nf, double z, PDF* pdf);
        double CxFQQB(int pid, double x, double mu, int nf, double z, PDF* pdf);
        double GxFGQ(int pid, double x, double mu, int nf, double z, PDF* pdf);
        double GxFGG(int pid, double x, double mu, int nf, double z, PDF* pdf);
        double SxF(int pid, double x, double mu, double z, PDF* pdf);
        double SxFC2P1(int pid, double x, double mu, double z, Hoppet *h);
        double PxPxF(int pid, double x, double mu);
        double P2xF(int pid, double x, double mu);

        // Convolution Functions for whole PDF Set
        std::vector<double> ConvSet(int pid, double x, double amu, int nf);
        std::vector<double> QConvQSet(int pid, double x, double amu, int nf);
        std::vector<double> QConvGSet(int pid, double x, double amu, int nf);
        std::vector<double> QConvGGSet(int pid, double x, double amu, int nf);
        std::vector<double> QConvQQSet(int pid, double x, double amu, int nf);
        std::vector<double> QConvQQPSet(int pid, double x, double amu, int nf);
        std::vector<double> GConvQSet(int pid, double x, double amu, int nf);
        std::vector<double> GConvGSet(int pid, double x, double amu, int nf);
        std::vector<double> GConvG1QSet(int pid, double x, double amu, int nf);
        std::vector<double> GConvG1GSet(int pid, double x, double amu, int nf);
        std::vector<double> CxFQQSet(int pid, double x, double mu, int nf, double z);
        std::vector<double> CxFQGSet(int pid, double x, double mu, int nf, double z);
        std::vector<double> CxFGQSet(int pid, double x, double mu, int nf, double z);
        std::vector<double> CxFGGSet(int pid, double x, double mu, int nf, double z);
        std::vector<double> CxFGG2Set(int pid, double x, double mu, int nf, double z);
        std::vector<double> CxFQQPSet(int pid, double x, double mu, int nf, double z);
        std::vector<double> CxFQQBSet(int pid, double x, double mu, int nf, double z);
        std::vector<double> GxFGQSet(int pid, double x, double mu, int nf, double z);
        std::vector<double> GxFGGSet(int pid, double x, double mu, int nf, double z);
        std::vector<double> SxFSet(int pid, double x, double mu, double z);


        //Perturbative Functions
        virtual std::vector<double> Pert(std::vector<double> Point);
        double Perturb(double Q, double Qt, double y, double amu);
        double X1Int(double s, double t, double u, double tmV, double amu, double x1, double Q, double Qt,int mode);
        double X2Int(double s, double t, double u, double tmV, double amu, double x2, double Q, double Qt,int mode);
        std::vector<double> X1X2Int(double x1, double x2, double s, double t, double u, double amu, double Q, double Qt);
        virtual std::vector<double> PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt)=0;
        virtual std::vector<double> PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt)=0;
        std::vector<double> Amp2QQ(double sh, double th, double uh, double Q, double Qt);
        std::vector<double> Amp2GQ(double sh, double th, double uh, double Q, double Qt);

        //Asymptotic Functions
        std::vector<double> Asym(std::vector<double> Point, Hoppet *h);
        virtual std::vector<double> Asym(std::vector<double> Point) {std::vector<double> x; return x;}
        double testAsym();
        virtual std::vector<double> GetAsym(double x1,double x2,double amu,double Qt,Hoppet *h) = 0;
        double SplitSud(int pid, double x, double mu, double qt);
        double Split(int pid, double x, double mu);
        double Split2(int pid, double x, double mu);
        double SplitQQ(int pid, double x, double mu, double z);
        double SplitQQ2(double x);
        double SplitQG(int pid, double x, double mu, double z);
        double SplitGQ(int pid, double x, double mu, double z);
        double SplitGG(int pid, double x, double mu, double z);
        double SplitGG2(int pid, double x, double mu, double z);
        virtual double ASud(double mu, double qt);

        
        std::vector<double> CalcConvolutionTerms(int i, int j, double x1, double x2, double Q, Hoppet *h);
        double C11(std::vector<double> C);
        double C10(int nf, std::vector<double> C);

        double C23(std::vector<double> C);
        double C22(int nf, std::vector<double> C);
        double C21(int nf, std::vector<double> C);
        double C20(int nf, std::vector<double> C);

        double C35(std::vector<double> C);
        double C34(int nf, std::vector<double> C);
        double C33(int nf, std::vector<double> C);
        double C32(int nf, std::vector<double> C);
        double C31(int nf, std::vector<double> C);
        double C30(int nf, std::vector<double> C);

        // Scale Dependent pieces of Asymptotic piece
        double C21Log(int i, int j, int nf, double x1, double x2, double Q, double muR, double muF);
        double C20Log(int i, int j, int nf, double x1, double x2, double Q, double muR, double muF);
        double C33Log(int i, int j, int nf, double x1, double x2, double Q, double muR, double muF);
        double C32Log(int i, int j, int nf, double x1, double x2, double Q, double muR, double muF);
        double C31Log(int i, int j, int nf, double x1, double x2, double Q, double muR, double muF);
        double C30Log(int i, int j, int nf, double x1, double x2, double Q, double muR, double muF);

        //Fixed Order Functions
        std::vector<double> FixedOrder(std::vector<double> Point);
        virtual std::vector<double> GetFO(double x1,double x2, double amu,double Qt)=0;
        double testFixedOrder();
        double P12(int i, int j, int nf, double x1, double x2, double muR, double Q, double muF);
        double P11(int i, int j, int nf, double x1, double x2, double muR, double Q, double muF);
        double P10(int i, int j, int nf, double x1, double x2, double muR, double Q, double muF);
        double P24(int i, int j, int nf, double x1, double x2, double muR, double Q, double muF);
        double P23(int i, int j, int nf, double x1, double x2, double muR, double Q, double muF);
        double P22(int i, int j, int nf, double x1, double x2, double muR, double Q, double muF);
        double P21(int i, int j, int nf, double x1, double x2, double muR, double Q, double muF);
        double P20(int i, int j, int nf, double x1, double x2, double muR, double Q, double muF);

        double P1ConvF(int i, double x, double muF, Hoppet *h);
        double P2ConvF(int i, double x, double muF, Hoppet *h);
        double P3ConvF(int i, double x, double muF, Hoppet *h);

        double P1P1ConvF(int i, double x, double muF, Hoppet *h);
        double P2P1ConvF(int i, double x, double muF, Hoppet *h);
        double P1P2ConvF(int i, double x, double muF, Hoppet *h);

        double P1P1P1ConvF(int i, double x, double muF, Hoppet *h);

        double C1ConvF(int i, double x, double muF);
        double C1xFqq(int pid, double x, double muF, double z);
        double C1xFqg(int pid, double x, double muF, double z);
        double C2ConvF(int i, double x, double muF, PDF *pdf);
        double C2xF(int i, double x, double muF, double z, PDF *pdf);
        double GetC1ConvF(int pid, double x, double muF);
        double GetC1P1ConvF(int pid, double x, double muF);
        double GetC1P1P1ConvF(int pid, double x, double muF);
        double GetC1P2ConvF(int pid, double x, double muF);
        double GetC2ConvF(int pid, double x, double muF);
        double GetC2P1ConvF(int pid, double x, double muF);

        double C1P1ConvF(int i, double x, double muF,Hoppet *h);
        double P1C1ConvF(int i, double x, double muF);
        double C1P2ConvF(int i, double x, double muF,Hoppet *h);
        double C2P1ConvF(int i, double x, double muF,Hoppet *h);

        double C1P1P1ConvF(int i, double x, double muF,Hoppet *h);

        double C1xP1xF(int pid, double x, double mu, double z);
        double P1xC1xF(int pid, double x, double mu, double z);
        double C2xP1xF(int pid, double x, double mu, double z, Hoppet *h);
        double C1xP1xP1xF(int pid, double x, double mu, double z, Hoppet *h);
        double SLogxF(int pid, double x, double mu, double z);
        double C1xP2xF(int pid, double x, double muF, double z, Hoppet *h);

        double ResumAsy(double sB);

        double Rp(double Q, double var1, double var2) {return pow(Q*Q-var1,2)+pow(Q*Q-var2,2);};
        double Rm(double Q, double var1, double var2) {return pow(Q*Q-var1,2)-pow(Q*Q-var2,2);};

        bool fitting = false;
        std::string RunMode;

        PDF* pdf;
        std::map<std::thread::id,PDF*> pdfThreaded;
        Hoppet *hoppet;
        std::map<std::thread::id,Hoppet*> hoppetThreaded;

        // K-Factor Fitting
        void FitKFactor();
        //Testing
        double AsymTest(double qt, int order);
    protected:
        //Thread Pool
        const unsigned int MaxThreads = std::thread::hardware_concurrency();
        int nThreads = MaxThreads;
        ThreadPool *pool;
        int set;

        // Scheme Dependent parameters
        std::string scheme;
        std::string mode;

        //For testing the C coefficients
        std::ofstream CxFValues;
        double bPt;

        //For writing out / reading in the C coefficients for future runs
        bool bWriteOutCxF = false, bReadInCxF = false;
        std::map<int,std::ofstream> CxFGridOut;
        std::map<int,std::ifstream> CxFGridIn;

        double XSect(double *x, double wgt);
        std::vector<int> PID;
        double A1Coeff;
        std::vector<double> A2Coeff;
        std::vector<double> A3Coeff;
        std::vector<double> B1Coeff;
        std::vector<double> B2Coeff;
        std::vector<double> B3Coeff;
        double DCoeff;
        double MCoeff;

        std::vector<double> A2c, A3c, B1c, B2c, B3c;

        CKM VKM;
        mapSud SudMap;
        mapCxF CxFMap;
        std::vector<OctNode*> testGrid;
        std::atomic<int> progress;

        std::vector<Grid2D*> cxfGrid;
        std::vector<Grid2D*> c1xfGrid;
        std::vector<Grid2D*> c1xP1xfGrid;
        std::vector<Grid2D*> c1xP1xP1xfGrid;
        std::vector<Grid2D*> c1xP2xfGrid;
        std::vector<Grid2D*> c2xfGrid;
        std::vector<Grid2D*> c2xP1xfGrid;
        Grid2D *sudGrid;
        const int nX = 161, nB = 36;
        Grid2D *crossingGrid;
        const int nQ = 30, nY = 50;
        std::vector<Grid3D*> gridMatched;

        Grid grid;
        bool incY;

        double SearchSudMap(double Q, double b);
        double SearchCxFMap(int i, double x, double mu, int nf);
        virtual double H(const double mu) {return 0;};
        virtual double H(const double mu, const double s, const double t, const double u) {return 0;};
        virtual double HJet(const double mu, const double Pj, const double s, const double t, const double u) {return 0;};
        bool HasJet, HasTop;
        double mB, gamB;

        const double hbarc2 = 0.38937966E9;
        const double gmu=1.16637E-5;
        const double ewAlpha=1.0/137.0359895;

        double mw, mz, mw2, mz2, ewDelA, mh, mh2, gamh;
        double ewAMZ, ewA, mt, ewDelRho, ewRho, sw2, sw, cw2, cw, A02;
        double ewDelR, ewDelKA, sw2Eff, swEff, cwEff, twEff;
        double aem, aemEZ, alphaEmMz, gWeak2, gWeak, gFermi, QU, QD;
        double XLU, XLD, XRU, XRD, QE, XLE, XRE;
        double wCoupl, zCoupl, aCoupl, hCoupl, gamW, gamW2;
        double gamWNLO, gamWMz, sw2EffMz, gamZ, gamZ2, gamZNLO, gamZMz, brWEn, brZee;

        std::atomic<int> A, B, C;
        int beam, kinCorr,  HOrder, FSR;
        int iNonPert, iCFlags, iProc, ngag;
        int iNptCut, lepasy, iPert;
        double fractN, ECM, R, bMax, Q0;

        std::vector<double> g;
        double md, mu, ms, mc, mb, xSect, pert, asym;
        double Qmin,Qmax,yMax;

        double C1, C2, C3, C4;
        const double nptCut = 100;
        double coupl = 0.5;
        int nModesResum, nModesPert, nModesAsym;

        PhaseSpace ps;
        bool WriteRoot;
        ROOT::RootOutput *root;

        const double aerr = 1E-16;
        const double rerr = 1E-4;
        const double serr = 1E-4;
        const int iacta = 2;
        const int iactb = 2;

        std::vector<double> AVec, BVec;

        void UniversalSud(int type, int nf) {return;};
        double bStar(double b) {return b/sqrt(1+pow(b/bMax,2));};

        PartType PType;
        const double p00=1,p02=-1.0*9.0/2.0/(8.0*8.0),p04=1.0*9.0*25.0*49.0/24.0/(pow(8,4));
        const double q01=-1.0/8.0,q03=9.0*25.0/6.0/pow(8.0,3);

        TString ProcessName, PDFName;
        int PDFSet;

        int nDim, FOrder, AOrder;
};

class DY : public Process{
    public:
        virtual void SetProcessType() {PType = PartType::qq;mB=mz;gamB=gamZNLO;nModesResum=2;nModesPert=5;nModesAsym=2;HasJet=false;};
        virtual double CxfCxf(double sB, double x1, double x2, int mode) =0;
        virtual std::vector<double> CxfCxfSet(double sB, double x1, double x2, int mode)=0;
        virtual std::vector<double> PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt)=0;
        virtual std::vector<double> PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt)=0;
        virtual std::vector<double> GetAsym(double x1,double x2,double amu,double Qt,Hoppet *h)=0;
        double PS(double * momentum) {return 0;};
        virtual double ME(double *args, double *wgts);
        static constexpr double CF=4.0/3.0,CA=3.0,ZETA3=1.2020569031595942854;
        double METest();
        double H(const double mu);
        void SetCoupling(double Q) {return;};
        void SetNDim() {nDim = 5;};
        int GetNDim() {return nDim;};
        std::vector<double> GetRangeLow(Settings* s);
        std::vector<double> GetRangeHigh(Settings* s);
        virtual std::vector<double> GetFO(double x1,double x2, double amu,double Qt){std::vector<double> x; return x;};

    protected:
        static double CAA[2], CZZ[2], CZA[2];
        static std::vector<double> angle, CM;
        double H1();
        double H2(const int nf);
};

class DYTot : public Process{
    public:
        static Process* Create() { return new DYTot(); }
        void SetProcessType() {PType = PartType::qq;mB=mz;gamB=gamZNLO;nModesResum=4;nModesPert=5;nModesAsym=2;HasJet=false;};
        double CxfCxf(double sB, double x1, double x2, int mode){return 0;}
        std::vector<double> CxfCxf(double sB, double x1, double x2);
        std::vector<double> Resum(std::vector<double>);
        std::vector<double> Asym(std::vector<double>);
        std::vector<double> Zjsudnpt(double eta, double qt, double Q, double x1, double x2);
        std::vector<double> CxfCxfSet(double sB, double x1, double x2, int mode){std::vector<double> x; return x;};
        std::vector<double> PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {std::vector<double> x; return x;}
        std::vector<double> PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {std::vector<double> x; return x;}
        std::vector<double> GetAsym(double x1,double x2,double amu,double Qt,Hoppet *h);
        double PS(double * momentum) {return 0;}
        double ME(double *args, double *wgts) {return 0;}
        void SetNDim() {return;}
        int GetNDim() {return 0;}
        double METest() {return 0;}
        double H(const double mu);
        static constexpr double CF=4.0/3.0,CA=3.0,ZETA3=1.2020569031595942854;
        void SetCoupling(double Q) {return;};
        std::vector<double> GetFO(double x1,double x2, double amu,double Qt){std::vector<double> x; return x;};
    protected:
        double H1();
        double H2(const int nf);
};

class ZU : virtual public DY{
    public:
        static Process* Create() { return new ZU(); }
        double CxfCxf(double sB, double x1, double x2, int mode);
        std::vector<double> CxfCxfSet(double sB, double x1, double x2, int mode){std::vector<double> x; return x;};
        std::vector<double> PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt);
        std::vector<double> PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt);
        std::vector<double> GetAsym(double x1,double x2,double amu,double Qt,Hoppet *h);
        double PS(double * momentum) {return 0;};
        double METest(){return 0;};
        std::vector<double> GetFO(double x1,double x2, double amu,double Qt);
};

class ZD : virtual public DY{
    public:
        static Process* Create() { return new ZD(); }
        double CxfCxf(double sB, double x1, double x2, int mode);
        std::vector<double> CxfCxfSet(double sB, double x1, double x2, int mode){std::vector<double> x; return x;};
        std::vector<double> PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt);
        std::vector<double> PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt);
        std::vector<double> GetAsym(double x1,double x2,double amu,double Qt,Hoppet *h);
        double PS(double * momentum) {return 0;};
        double METest(){return 0;};
        std::vector<double> GetFO(double x1,double x2, double amu,double Qt);
};

class Z0 : public ZD, public ZU{
    public:
        static Process* Create() { return new Z0(); };
        double CxfCxf(double sB, double x1, double x2, int mode);
        std::vector<double> CxfCxfSet(double sB, double x1, double x2, int mode){std::vector<double> x; return x;};
        std::vector<double> PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt);
        std::vector<double> PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt);
        std::vector<double> GetAsym(double x1,double x2,double amu,double Qt,Hoppet *h);
        double PS(double * momentum) {return 0;};
        double METest(){return 0;};
        void SetCoupling(double Q);
        void SetFlavorCoupling();
        std::vector<double> GetFO(double x1,double x2, double amu,double Qt){std::vector<double> x; return x;};
    protected:
        double zeff[2];
};

class A0 : public ZD, public ZU{
    public:
        static Process* Create() { return new A0(); };
        double CxfCxf(double sB, double x1, double x2, int mode);
        std::vector<double> CxfCxfSet(double sB, double x1, double x2, int mode){std::vector<double> x; return x;};
        std::vector<double> PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt);
        std::vector<double> PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt);
        std::vector<double> GetAsym(double x1,double x2,double amu,double Qt,Hoppet *h);
        double PS(double * momentum) {return 0;};
        double METest(){return 0;};
        void SetCoupling(double Q);
        std::vector<double> GetFO(double x1,double x2, double amu,double Qt){std::vector<double> x; return x;};
    protected:
        double aeff[2];
};

class Wpm : public DY{
    public:
        double CxfCxf(double sB, double x1, double x2, int mode){return 0;};
        std::vector<double> CxfCxfSet(double sB, double x1, double x2, int mode){std::vector<double> x; return x;};
        virtual std::vector<double> PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt)=0;
        virtual std::vector<double> PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt)=0;
        virtual std::vector<double> GetAsym(double x1,double x2,double amu,double Qt,Hoppet *h)=0;
        double PS(double * momentum) {return 0;};
        double ME(double *args, double *wgts);
        double METest(){return 0;};
        void SetCoupling(double Q) {return;};
        std::vector<double> GetFO(double x1,double x2, double amu,double Qt){std::vector<double> x; return x;};
    protected:
        int sign;
};

class Wp : public Wpm{
    public:
        static Process* Create() { return new Wp(); }
        double CxfCxf(double sB, double x1, double x2, int mode);
        std::vector<double> CxfCxfSet(double sB, double x1, double x2, int mode){std::vector<double> x; return x;};
        std::vector<double> PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt);
        std::vector<double> PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt);
        std::vector<double> GetAsym(double x1,double x2,double amu,double Qt,Hoppet *h);
        double PS(double * momentum) {return 0;};
        double METest(){return 0;};
        std::vector<double> GetFO(double x1,double x2, double amu,double Qt){std::vector<double> x; return x;};
};

class Wm : public Wpm{
    public:
        static Process* Create() { return new Wm(); }
        double CxfCxf(double sB, double x1, double x2, int mode);
        std::vector<double> CxfCxfSet(double sB, double x1, double x2, int mode){std::vector<double> x; return x;};
        std::vector<double> PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt);
        std::vector<double> PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt);
        std::vector<double> GetAsym(double x1,double x2,double amu,double Qt,Hoppet *h);
        double PS(double * momentum) {return 0;};
        double METest(){return 0;};
        std::vector<double> GetFO(double x1,double x2, double amu,double Qt){std::vector<double> x; return x;};
};

class H0 : public Process{
    public:
        void SetProcessType() {PType = PartType::gg;nModesResum=1;nModesPert=1;nModesAsym=1;HasJet=false;};
        static Process* Create() { return new H0(); }
        double CxfCxf(double sB, double x1, double x2, int mode);
        std::vector<double> CxfCxfSet(double sB, double x1, double x2, int mode){std::vector<double> x; return x;};
        std::vector<double> PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt);
        std::vector<double> PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt);
        std::vector<double> GetAsym(double x1,double x2,double amu,double Qt,Hoppet *h);
        double PS(double * momentum) {return 0;};
        double ME(double *args, double *wgts);
        void SetNDim() {return;};
        int GetNDim() {return 0;};
        double METest();
        double H(const double mu);
        static constexpr double CF=4.0/3.0,CA=3.0,ZETA3=1.2020569031595942854;
        double Ch(const double mQ);
        void SetCoupling(double Q) {return;};
        std::vector<double> GetFO(double x1,double x2, double amu,double Qt){std::vector<double> x; return x;};
    protected:
        double Enfs(double Q);
        double H1();
        double H1(const double mQ);
        double H2(const int nf, const double mQ);
        double Hamp2GG(const double sh, const double th, const double uh, const double Q, const double Qt);
        double Hamp2GQ(const double sh, const double th, const double uh, const double Q, const double Qt);
        double Hamp2QQ(const double sh, const double th, const double uh, const double Q, const double Qt);
};

class HJ : public Process{
    public:
        void SetProcessType() {PType = PartType::gg;nModesResum=1;nModesPert=1;nModesAsym=1;HasJet=true;};
        void NonUniversal(int nf, std::map<std::string,double> &coef);
        static Process* Create() { return new HJ(); }
        double CxfCxf(double sB, double x1, double x2, int mode);
        std::vector<double> CxfCxfSet(double sB, double x1, double x2, int mode){std::vector<double> x; return x;};
        std::vector<double> PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {std::vector<double> x; return x;};
        std::vector<double> PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {std::vector<double> x; return x;};
        std::vector<double> GetAsym(double x1,double x2,double amu,double Qt,Hoppet *h);
        double HJet(const double mu, const double Pj, const double s, const double t, const double u);
        double PS(double * momentum) {return 0;};
        double ME(double *args, double *wgts);
        void SetNDim() {return;};
        int GetNDim() {return 0;};
        double METest(){return 0;};
        void SetCoupling(double Q) {return;};
        std::vector<double> GetFO(double x1,double x2, double amu,double Qt){std::vector<double> x; return x;};
    protected:
        double H0(const double s, const double t, const double u);
        double H1(const double mu, const double Pj, const double s, const double t, const double u, const int nf);
        double muR;
};

class AA : public Process{
    public:
        void SetProcessType() {PType = PartType::qq;};
        static Process* Create() { return new AA(); }
        double CxfCxf(double sB, double x1, double x2, int mode){return 0;};
        std::vector<double> CxfCxfSet(double sB, double x1, double x2, int mode){std::vector<double> x; return x;};
        std::vector<double> PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {std::vector<double> x; return x;};
        std::vector<double> PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {std::vector<double> x; return x;};
        std::vector<double> GetAsym(double x1,double x2,double amu,double Qt,Hoppet *h){std::vector<double> x; return x;};
        double H(const double mu, const double s, const double t, const double u);
        double PS(double * momentum) {return 0;};
        double ME(double *args, double *wgts){return 0;};
        void SetNDim() {return;};
        int GetNDim() {return 0;};
        double METest(){return 0;};
        void SetCoupling(double Q) {return;};
        std::vector<double> GetFO(double x1,double x2, double amu,double Qt){std::vector<double> x; return x;};
    protected:
        double H1(const double mu, const double s, const double t, const double u);
        double H2(const double mu, const double s, const double t, const double u);
        double ALO(const double v);
        double F02(const double mu, const double s, const double t, const double u);
        double As(const double mu, const double s, const double t, const double u);
        double Bs(const double mu, const double s, const double t, const double u);
        double D2s(const double mu, const double s, const double t, const double u);
        double E3s(const double mu, const double s, const double t, const double u);
        double F11(const double mu, const double s, const double t, const double u);
        double G1s(const double mu, const double s, const double t, const double u);
};

class AG : public Process{
    public:
        void SetProcessType() {PType = PartType::qq;};
        static Process* Create() { return new AG(); }
        double CxfCxf(double sB, double x1, double x2, int mode){return 0;};
        std::vector<double> CxfCxfSet(double sB, double x1, double x2, int mode){std::vector<double> x; return x;};
        std::vector<double> PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {std::vector<double> x; return x;};
        std::vector<double> PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {std::vector<double> x; return x;};
        std::vector<double> GetAsym(double x1,double x2,double amu,double Qt,Hoppet *h){std::vector<double> x; return x;};
        double PS(double * momentum) {return 0;};
        double ME(double *args, double *wgts){return 0;};
        void SetNDim() {return;};
        int GetNDim() {return 0;};
        double METest(){return 0;};
        void SetCoupling(double Q) {return;};
        std::vector<double> GetFO(double x1,double x2, double amu,double Qt){std::vector<double> x; return x;};
};

class ZZ : public Process{
    public:
        void SetProcessType() {PType = PartType::qq;};
        static Process* Create() { return new ZZ(); }
        double CxfCxf(double sB, double x1, double x2, int mode){return 0;};
        std::vector<double> CxfCxfSet(double sB, double x1, double x2, int mode){std::vector<double> x; return x;};
        std::vector<double> PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {std::vector<double> x; return x;};
        std::vector<double> PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {std::vector<double> x; return x;};
        std::vector<double> GetAsym(double x1,double x2,double amu,double Qt,Hoppet *h){std::vector<double> x; return x;};
        double PS(double * momentum) {return 0;};
        double ME(double *args, double *wgts){return 0;};
        void SetNDim() {return;};
        int GetNDim() {return 0;};
        double METest(){return 0;};
        void SetCoupling(double Q) {return;};
        std::vector<double> GetFO(double x1,double x2, double amu,double Qt){std::vector<double> x; return x;};
};

class ZG : public Process{
    public:
        void SetProcessType() {PType = PartType::qq;};
        static Process* Create() { return new ZG(); }
        double CxfCxf(double sB, double x1, double x2, int mode){return 0;};
        std::vector<double> CxfCxfSet(double sB, double x1, double x2, int mode){std::vector<double> x; return x;};
        std::vector<double> PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {std::vector<double> x; return x;};
        std::vector<double> PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {std::vector<double> x; return x;};
        std::vector<double> GetAsym(double x1,double x2,double amu,double Qt,Hoppet *h){std::vector<double> x; return x;};
        double PS(double * momentum) {return 0;};
        double ME(double *args, double *wgts){return 0;};
        void SetNDim() {return;};
        int GetNDim() {return 0;};
        double METest(){return 0;};
        void SetCoupling(double Q) {return;};
        std::vector<double> GetFO(double x1,double x2, double amu,double Qt){std::vector<double> x; return x;};
};

class WW : public Process{
    public:
        void SetProcessType() {PType = PartType::qq;};
        static Process* Create() { return new WW(); }
        double CxfCxf(double sB, double x1, double x2, int mode){return 0;};
        std::vector<double> CxfCxfSet(double sB, double x1, double x2, int mode){std::vector<double> x; return x;};
        std::vector<double> PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {std::vector<double> x; return x;};
        std::vector<double> PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {std::vector<double> x; return x;};
        std::vector<double> GetAsym(double x1,double x2,double amu,double Qt,Hoppet *h){std::vector<double> x; return x;};
        double PS(double * momentum) {return 0;};
        double ME(double *args, double *wgts){return 0;};
        void SetNDim() {return;};
        int GetNDim() {return 0;};
        double METest(){return 0;};
        void SetCoupling(double Q) {return;};
        std::vector<double> GetFO(double x1,double x2, double amu,double Qt){std::vector<double> x; return x;};
};

class Wtb : public Process{
    public:
        void SetProcessType() {PType = PartType::qq;HasJet=true;nModesResum=2;nModesPert=5;nModesAsym=2;HasTop=true;};
        static Process* Create() { return new Wtb(); }
        void NonUniversal(int nf, std::map<std::string,double> &coef);
        double CxfCxf(double sB, double x1, double x2, int mode);
        std::vector<double> CxfCxfSet(double sB, double x1, double x2, int mode){std::vector<double> x; return x;};
        std::vector<double> Pert(std::vector<double> Point);
        std::vector<double> PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {std::vector<double> x; return x;};
        std::vector<double> PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {std::vector<double> x; return x;};
        std::vector<double> GetAsym(double x1,double x2,double amu,double Qt,Hoppet *h);
        double PS(double * momentum) {return 0;};
        double ME(double *args, double *wgts);
        void SetNDim() {return;};
        int GetNDim() {return 0;};
        double METest(){return 0;};
        void SetCoupling(double Q) {return;};
        std::vector<double> GetFO(double x1,double x2, double amu,double Qt){std::vector<double> x; return x;};
    protected:
        double jetYCut, g2, Vi, Vf, GammaW2;
        double HJet(const double mu, const double Pj, const double s, const double t, const double u);
        double H1(const double s, const double t, const double u, const double PJ2, const double mu2);
        double M2qq(std::map<int,TLorentzVector> pLabIn, std::map<int,TLorentzVector> pLabOut, double scale2);
        double M2qg(std::map<int,TLorentzVector> pLabIn, std::map<int,TLorentzVector> pLabOut, double scale2);
};
#endif
