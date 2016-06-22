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

#include "Settings.hh"
#include "Pdf.hh"

enum class PartType {
    gg,
    qq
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
        return (std::get<0>(v0) == std::get<0>(v0) &&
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
        return (std::get<0>(v0) == std::get<0>(v0) &&
                std::get<1>(v0) == std::get<1>(v1) &&
                std::get<2>(v0) == std::get<2>(v1) &&
                std::get<3>(v0) == std::get<3>(v1) );
    }
};

typedef std::unordered_map<const key_sud,double,SudHash,SudEqual> mapSud;
typedef std::unordered_map<const key_cxf,double,CxFHash,CxFEqual> mapCxF;

class Process{
    public:
        void InitConstants(Settings* s);
        void SetPDF(PDF* pdfIn){pdf = pdfIn;};
        void SetC1C4();
        virtual std::map<std::string,double> ABSetup(int nf);
        void TestAB(std::map<std::string,double> ABCoefficients);
        virtual void SetProcessType() = 0;
        double YMaximum(double q, double qT);

        virtual double PS(double * momentum) =0;
        virtual double ME(double * momentum, Settings* s) =0;
        virtual double METest() =0;
        virtual void setNDim() =0;
        virtual int getNDim() =0;
        bool cuts();

        // Resummation Functions
        std::vector<double> Resum(double Q, double Qt, double y);
        double Zjsudnpt(double z, double Q, double Qt, double x1, double x2, int mode);
        double NonPert(double sB, double Q, double xa, double xb);
        double Sudakov(double sB, double Q);
        double SudInt(double dlmu2, double Q);
        virtual double CxfCxf(double sB, double x1, double x2, int mode)=0;
        double ResumAsy(double b, double x1, double x2, double s, double qt, int mode);
        std::vector<double> FICIS(double b,double x1, double x2, double s, double qt, int mode);
        double FIC(double b,double x1, double x2,double s, double qt, int mode);
        double FIS(double b,double x1, double x2,double s, double qt, int mode);

        // Convolution Functions
        double Conv(int pid, double x, double amu, int nf);
        double QConvQ(int pid, double x, double amu, int nf);
        double QConvG(int pid, double x, double amu, int nf);
        double QConvGG(int pid, double x, double amu, int nf);
        double QConvQQ(int pid, double x, double amu, int nf);
        double QConvQQP(int pid, double x, double amu, int nf);
        double GConvQ(int pid, double x, double amu, int nf);
        double GConvG(int pid, double x, double amu, int nf);
        double GConvG1Q(int pid, double x, double amu, int nf);
        double GConvG1G(int pid, double x, double amu, int nf);
        double CxFQQ(int pid, double x, double mu, int nf, double z);
        double CxFQG(int pid, double x, double mu, int nf, double z);
        double CxFGQ(int pid, double x, double mu, int nf, double z);
        double CxFGG(int pid, double x, double mu, int nf, double z);
        double CxFGG2(int pid, double x, double mu, int nf, double z);
        double CxFQQP(int pid, double x, double mu, int nf, double z);
        double CxFQQB(int pid, double x, double mu, int nf, double z);
        double GxFGQ(int pid, double x, double mu, int nf, double z);
        double GxFGG(int pid, double x, double mu, int nf, double z);
        double SxF(int pid, double x, double mu, double z);

        //Perturbative Functions
        std::vector<double> Pert(double Q, double Qt, double y);
        double Perturb(double Q, double Qt, double y, double amu);
        double X1Int(double s, double t, double u, double tmV, double amu, double x1, double Q, double Qt,int mode);
        double X2Int(double s, double t, double u, double tmV, double amu, double x2, double Q, double Qt,int mode);
        std::vector<double> X1X2Int(double x1, double x2, double s, double t, double u, double amu, double Q, double Qt);
        virtual std::vector<double> PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt)=0;
        virtual std::vector<double> PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt)=0;
        std::vector<double> Amp2QQ(double sh, double th, double uh, double Q, double Qt);
        std::vector<double> Amp2GQ(double sh, double th, double uh, double Q, double Qt);

        //Asymptotic Functions
        std::vector<double> Asym(double Q, double Qt, double y);
        virtual std::vector<double> GetAsym(double x1,double x2,double amu,double Qt) = 0;
        double SplitSud(int pid, double x, double mu, double qt);
        double Split(int pid, double x, double mu);
        double SplitQ(int pid, double x, double mu, double z);
        double SplitQ2(double x);
        double SplitG(int pid, double x, double mu, double z);
        virtual double ASud(double mu, double qt);

        double ResumAsy(double sB);

        double Rp(double Q, double var1, double var2) {return pow(Q*Q-var1,2)+pow(Q*Q-var2,2);};
        double Rm(double Q, double var1, double var2) {return pow(Q*Q-var1,2)-pow(Q*Q-var2,2);};

    protected:
        mapSud SudMap;
        mapCxF CxFMap;
        double SearchSudMap(double Q, double b);
        double SearchCxFMap(int i, double x, double mu, int nf);
        virtual double H(const double mu) {return 0;};
        double hbarc2, gmu, ewAlpha, mw, mz, mw2, mz2, ewDelA;
        double ewAMZ, ewA, mt, ewDelRho, ewRho, sw2, sw, cw2, cw, A02;
        double ewDelR, ewDelKA, sw2Eff, swEff, cwEff, twEff;
        double aem, aemEZ, alphaEmMz, gWeak2, gWeak, gFermi, QU, QD;
        double XLU, XLD, XRU, XRD, QE, XLE, XRE;
        double wCoupl, zCoupl, aCoupl, hCoupl, gamW, gamW2;
        double gamWNLO, gamWMz, sw2EffMz, gamZ, gamZ2, gamZNLO, gamZMz, brWEn, brZee;
        std::map<std::string, double> gridPoint;
        int LTO, beam, kinCorr, resumType, A, B, C, HOrder, FSR, iFast;
        int iNonPert, iCFlags, iProc, ngag;
        int iNptCut, lepasy, nf, iPert;
        double fractN, ECM, R, bMax, g[3], Q0;
        double md, mu, ms, mc, mb, xSect, pert, asym;
        PDF* pdf;
        double C1, C2, C3, C4;
        const double nptCut = 100;
        const double coupl = 0.5;

        const double aerr = 1E-6;
        const double rerr = 1E-16;
        const double serr = 1E-4;
        const int iacta = 2;
        const int iactb = 2;

        std::vector<double> AVec, BVec;

        void UniversalSud(int type, int nf) {return;};
        double bStar(double b) {return b/sqrt(1+pow(b/bMax,2));};

        PartType PType;
        const double p00=1,p02=-1.0*9.0/2.0/(8.0*8.0),p04=1.0*9.0*25.0*49.0/24.0/(pow(8,4));
        const double q01=-1.0/8.0,q03=9.0*25.0/6.0/pow(8.0,3);
};

class DY : public Process{
    public:
        void SetProcessType() {PType = PartType::qq;};
        static Process* Create() { return new DY(); }
        double CxfCxf(double sB, double x1, double x2, int mode);
        double FastCxfCxf(double sB) {return 0;};
        double GridCxfCxf(double sB) {return 0;};
        double FullCxfCxf(double sB) {return 0;};
        std::vector<double> PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt);
        std::vector<double> PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt);
        std::vector<double> GetAsym(double x1,double x2,double amu,double Qt);
        double PS(double * momentum) {return 0;};
        double ME(double * momentum, Settings* s) {return 0;};
        void setNDim() {return;};
        int getNDim() {return 0;};
        static constexpr double CF=4.0/3.0,CA=3.0,ZETA3=1.2020569031595942854;
        double METest();
        double H(const double mu);

    protected:
        static double CAA[2], CZZ[2], CZA[2];
        static std::vector<double> angle, CM;
        static constexpr double H1();
        static constexpr double H2(const int nf);
};

class Wpm : public Process{
    public:
        void SetProcessType() {PType = PartType::qq;};
        static Process* Create() { return new Wpm(); }
        double CxfCxf(double sB, double x1, double x2, int mode){return 0;};
        double FastCxfCxf(double sB) {return 0;};
        double GridCxfCxf(double sB) {return 0;};
        double FullCxfCxf(double sB) {return 0;};
        std::vector<double> PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {std::vector<double> x; return x;};
        std::vector<double> PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {std::vector<double> x; return x;};
        std::vector<double> GetAsym(double x1,double x2,double amu,double Qt){std::vector<double> x; return x;};
        double PS(double * momentum) {return 0;};
        double ME(double * momentum, Settings* s) {return 0;};
        void setNDim() {return;};
        int getNDim() {return 0;};
        double METest(){return 0;};
};

class Wp : public Wpm{
    public:
        void SetProcessType() {PType = PartType::qq;};
        static Process* Create() { return new Wp(); }
        double CxfCxf(double sB, double x1, double x2, int mode){return 0;};
        double FastCxfCxf(double sB) {return 0;};
        double GridCxfCxf(double sB) {return 0;};
        double FullCxfCxf(double sB) {return 0;};
        std::vector<double> PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {std::vector<double> x; return x;};
        std::vector<double> PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {std::vector<double> x; return x;};
        std::vector<double> GetAsym(double x1,double x2,double amu,double Qt){std::vector<double> x; return x;};
        double PS(double * momentum) {return 0;};
        double ME(double * momentum, Settings* s) {return 0;};
        void setNDim() {return;};
        int getNDim() {return 0;};
        double METest(){return 0;};
};

class Wm : public Wpm{
    public:
        void SetProcessType() {PType = PartType::qq;};
        static Process* Create() { return new Wm(); }
        double CxfCxf(double sB, double x1, double x2, int mode){return 0;};
        double FastCxfCxf(double sB) {return 0;};
        double GridCxfCxf(double sB) {return 0;};
        double FullCxfCxf(double sB) {return 0;};
        std::vector<double> PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {std::vector<double> x; return x;};
        std::vector<double> PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {std::vector<double> x; return x;};
        std::vector<double> GetAsym(double x1,double x2,double amu,double Qt){std::vector<double> x; return x;};
        double PS(double * momentum) {return 0;};
        double ME(double * momentum, Settings* s) {return 0;};
        void setNDim() {return;};
        int getNDim() {return 0;};
        double METest(){return 0;};
};

class Higgs : public Process{
    public:
        void SetProcessType() {PType = PartType::qq;};
        static Process* Create() { return new Higgs(); }
        double CxfCxf(double sB, double x1, double x2, int mode){return 0;};
        double FastCxfCxf(double sB) {return 0;};
        double GridCxfCxf(double sB) {return 0;};
        double FullCxfCxf(double sB) {return 0;};
        std::vector<double> PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {std::vector<double> x; return x;};
        std::vector<double> PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {std::vector<double> x; return x;};
        std::vector<double> GetAsym(double x1,double x2,double amu,double Qt){std::vector<double> x; return x;};
        double PS(double * momentum) {return 0;};
        double ME(double * momentum, Settings* s) {return 0;};
        void setNDim() {return;};
        int getNDim() {return 0;};
        double METest(){return 0;};
};

class ZU : public Process{
    public:
        void SetProcessType() {PType = PartType::qq;};
        static Process* Create() { return new ZU(); }
        double CxfCxf(double sB, double x1, double x2, int mode){return 0;};
        double FastCxfCxf(double sB) {return 0;};
        double GridCxfCxf(double sB) {return 0;};
        double FullCxfCxf(double sB) {return 0;};
        std::vector<double> PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {std::vector<double> x; return x;};
        std::vector<double> PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {std::vector<double> x; return x;};
        std::vector<double> GetAsym(double x1,double x2,double amu,double Qt){std::vector<double> x; return x;};
        double PS(double * momentum) {return 0;};
        double ME(double * momentum, Settings* s) {return 0;};
        void setNDim() {return;};
        int getNDim() {return 0;};
        double METest(){return 0;};
};

class ZD : public Process{
    public:
        void SetProcessType() {PType = PartType::qq;};
        static Process* Create() { return new ZD(); }
        double CxfCxf(double sB, double x1, double x2, int mode){return 0;};
        double FastCxfCxf(double sB) {return 0;};
        double GridCxfCxf(double sB) {return 0;};
        double FullCxfCxf(double sB) {return 0;};
        std::vector<double> PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {std::vector<double> x; return x;};
        std::vector<double> PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {std::vector<double> x; return x;};
        std::vector<double> GetAsym(double x1,double x2,double amu,double Qt){std::vector<double> x; return x;};
        double PS(double * momentum) {return 0;};
        double ME(double * momentum, Settings* s) {return 0;};
        void setNDim() {return;};
        int getNDim() {return 0;};
        double METest(){return 0;};
};

class Z0 : public Process{
    public:
        void SetProcessType() {PType = PartType::qq;};
        static Process* Create() { return new Z0(); }
        double CxfCxf(double sB, double x1, double x2, int mode){return 0;};
        double FastCxfCxf(double sB) {return 0;};
        double GridCxfCxf(double sB) {return 0;};
        double FullCxfCxf(double sB) {return 0;};
        std::vector<double> PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {std::vector<double> x; return x;};
        std::vector<double> PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {std::vector<double> x; return x;};
        std::vector<double> GetAsym(double x1,double x2,double amu,double Qt){std::vector<double> x; return x;};
        double PS(double * momentum) {return 0;};
        double ME(double * momentum, Settings* s) {return 0;};
        void setNDim() {return;};
        int getNDim() {return 0;};
        double METest(){return 0;};
    protected:
        double zeff[2];
};

class H0 : public Process{
    public:
        void SetProcessType() {PType = PartType::gg;};
        static Process* Create() { return new H0(); }
        double CxfCxf(double sB, double x1, double x2, int mode){return 0;};
        double FastCxfCxf(double sB) {return 0;};
        double GridCxfCxf(double sB) {return 0;};
        double FullCxfCxf(double sB) {return 0;};
        std::vector<double> PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {std::vector<double> x; return x;};
        std::vector<double> PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {std::vector<double> x; return x;};
        std::vector<double> GetAsym(double x1,double x2,double amu,double Qt){std::vector<double> x; return x;};
        double PS(double * momentum) {return 0;};
        double ME(double * momentum, Settings* s) {return 0;};
        void setNDim() {return;};
        int getNDim() {return 0;};
        double METest(){return 0;};
};

class HJ : public Process{
    public:
        void SetProcessType() {PType = PartType::gg;};
        static Process* Create() { return new HJ(); }
        double CxfCxf(double sB, double x1, double x2, int mode){return 0;};
        double FastCxfCxf(double sB) {return 0;};
        double GridCxfCxf(double sB) {return 0;};
        double FullCxfCxf(double sB) {return 0;};
        std::vector<double> PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {std::vector<double> x; return x;};
        std::vector<double> PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {std::vector<double> x; return x;};
        std::vector<double> GetAsym(double x1,double x2,double amu,double Qt){std::vector<double> x; return x;};
        double PS(double * momentum) {return 0;};
        double ME(double * momentum, Settings* s) {return 0;};
        void setNDim() {return;};
        int getNDim() {return 0;};
        double METest(){return 0;};
};

class AA : public Process{
    public:
        void SetProcessType() {PType = PartType::qq;};
        static Process* Create() { return new AA(); }
        double CxfCxf(double sB, double x1, double x2, int mode){return 0;};
        double FastCxfCxf(double sB) {return 0;};
        double GridCxfCxf(double sB) {return 0;};
        double FullCxfCxf(double sB) {return 0;};
        std::vector<double> PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {std::vector<double> x; return x;};
        std::vector<double> PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {std::vector<double> x; return x;};
        std::vector<double> GetAsym(double x1,double x2,double amu,double Qt){std::vector<double> x; return x;};
        double PS(double * momentum) {return 0;};
        double ME(double * momentum, Settings* s) {return 0;};
        void setNDim() {return;};
        int getNDim() {return 0;};
        double METest(){return 0;};
};

class AG : public Process{
    public:
        void SetProcessType() {PType = PartType::qq;};
        static Process* Create() { return new AG(); }
        double CxfCxf(double sB, double x1, double x2, int mode){return 0;};
        double FastCxfCxf(double sB) {return 0;};
        double GridCxfCxf(double sB) {return 0;};
        double FullCxfCxf(double sB) {return 0;};
        std::vector<double> PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {std::vector<double> x; return x;};
        std::vector<double> PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {std::vector<double> x; return x;};
        std::vector<double> GetAsym(double x1,double x2,double amu,double Qt){std::vector<double> x; return x;};
        double PS(double * momentum) {return 0;};
        double ME(double * momentum, Settings* s) {return 0;};
        void setNDim() {return;};
        int getNDim() {return 0;};
        double METest(){return 0;};
};

class ZZ : public Process{
    public:
        void SetProcessType() {PType = PartType::qq;};
        static Process* Create() { return new ZZ(); }
        double CxfCxf(double sB, double x1, double x2, int mode){return 0;};
        double FastCxfCxf(double sB) {return 0;};
        double GridCxfCxf(double sB) {return 0;};
        double FullCxfCxf(double sB) {return 0;};
        std::vector<double> PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {std::vector<double> x; return x;};
        std::vector<double> PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {std::vector<double> x; return x;};
        std::vector<double> GetAsym(double x1,double x2,double amu,double Qt){std::vector<double> x; return x;};
        double PS(double * momentum) {return 0;};
        double ME(double * momentum, Settings* s) {return 0;};
        void setNDim() {return;};
        int getNDim() {return 0;};
        double METest(){return 0;};
};

class ZG : public Process{
    public:
        void SetProcessType() {PType = PartType::qq;};
        static Process* Create() { return new ZG(); }
        double CxfCxf(double sB, double x1, double x2, int mode){return 0;};
        double FastCxfCxf(double sB) {return 0;};
        double GridCxfCxf(double sB) {return 0;};
        double FullCxfCxf(double sB) {return 0;};
        std::vector<double> PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {std::vector<double> x; return x;};
        std::vector<double> PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {std::vector<double> x; return x;};
        std::vector<double> GetAsym(double x1,double x2,double amu,double Qt){std::vector<double> x; return x;};
        double PS(double * momentum) {return 0;};
        double ME(double * momentum, Settings* s) {return 0;};
        void setNDim() {return;};
        int getNDim() {return 0;};
        double METest(){return 0;};
};

class WW : public Process{
    public:
        void SetProcessType() {PType = PartType::qq;};
        static Process* Create() { return new WW(); }
        double CxfCxf(double sB, double x1, double x2, int mode){return 0;};
        double FastCxfCxf(double sB) {return 0;};
        double GridCxfCxf(double sB) {return 0;};
        double FullCxfCxf(double sB) {return 0;};
        std::vector<double> PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {std::vector<double> x; return x;};
        std::vector<double> PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {std::vector<double> x; return x;};
        std::vector<double> GetAsym(double x1,double x2,double amu,double Qt){std::vector<double> x; return x;};
        double PS(double * momentum) {return 0;};
        double ME(double * momentum, Settings* s) {return 0;};
        void setNDim() {return;};
        int getNDim() {return 0;};
        double METest(){return 0;};
};

class WPrime : public Process{
    public:
        void SetProcessType() {PType = PartType::qq;};
        static Process* Create() { return new WPrime(); }
        double CxfCxf(double sB, double x1, double x2, int mode){return 0;};
        double FastCxfCxf(double sB) {return 0;};
        double GridCxfCxf(double sB) {return 0;};
        double FullCxfCxf(double sB) {return 0;};
        std::vector<double> PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {std::vector<double> x; return x;};
        std::vector<double> PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {std::vector<double> x; return x;};
        std::vector<double> GetAsym(double x1,double x2,double amu,double Qt){std::vector<double> x; return x;};
        double PS(double * momentum) {return 0;};
        double ME(double * momentum, Settings* s) {return 0;};
        void setNDim() {return;};
        int getNDim() {return 0;};
        double METest(){return 0;};
};
#endif
