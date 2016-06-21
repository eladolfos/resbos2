#ifndef PROCESS_H
#define PROCESS_H

#include <iostream>
#include <algorithm>
#include <cmath>
#include <map>
#include <functional>
#include <vector>

#include "Settings.hh"
#include "Pdf.hh"

enum class PartType {
    gg,
    qq
};


class Process{
    public:
        void InitConstants(Settings* s);
        void SetPDF(PDF* pdfIn){pdf = pdfIn;};
        void SetC1C4();
        virtual std::map<std::string,double> ABSetup(PartType parts, int nf);
        void TestAB(std::map<std::string,double> ABCoefficients);

        virtual double PS(double * momentum) =0;
        virtual double ME(double * momentum, Settings* s) =0;
        virtual double METest() =0;
        virtual void setNDim() =0;
        virtual int getNDim() =0;
        bool cuts();

        void CalcXSect();
        void LO() {return;};
        void Resum() {return;};
        void DelSig() {return;};
        void Asym() {return;};
        void Pert() {return;};

        double Resum(double Q, double Qt, double y);
        double YMaximum(double q, double qT);
        double Zjsudnpt(double z, double Q, double Qt, double x1, double x2);
        double NonPert(double sB, double Q, double xa, double xb);
        double Sudakov(double sB, double Q);
        double SudInt(double dlmu2, double Q);
        double CxfCxf(double sB, double x1, double x2);
        double ResumAsy(double b, double x1, double x2, double s, double qt);
        std::vector<double> FICIS(double b,double x1, double x2, double s, double qt);
        double FIC(double b,double x1, double x2,double s, double qt);
        double FIS(double b,double x1, double x2,double s, double qt);

        double Pert(double Q, double Qt, double y);
        double Perturb(double Q, double Qt, double y, double amu);
        double X1Int(double s, double t, double u, double tmV, double amu, double x1, double Q, double Qt);
        double X2Int(double s, double t, double u, double tmV, double amu, double x2, double Q, double Qt);
        double X1X2Int(double x1, double x2, double s, double t, double u, double amu, double Q, double Qt);
        virtual double PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt)=0;
        virtual double PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt)=0;
        double Amp2QQ(double sh, double th, double uh, double Q, double Qt);
        double Amp2GQ(double sh, double th, double uh, double Q, double Qt);

        double Asym(double Q, double Qt, double y);
        double Asympto(double x1, double x2, double amu, double Q, double Qt, double y);

        virtual double FastCxfCxf(double sB) = 0;
        virtual double GridCxfCxf(double sB) = 0;
        virtual double FullCxfCxf(double sB) = 0;
        double Conv(PartType parts, int pid, double x, double amu, int nf);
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
        double as(double X);

        double SplitSud(PartType type, int pid, double x, double mu, double qt);
        double Split(int pid, double x, double mu);
        virtual double ASud(PartType type, double mu, double qt);
        double SplitQ(int pid, double x, double mu, double z);
        double SplitQ2(double x);
        double SplitG(int pid, double x, double mu, double z);

        double Cjxfj(int pid, double x, double amu, double z);
        double CjxfjCfg(int pid, double x, double amu, double z);

        double Cjxfg(int pid, double x, double amu, double z);
        double CjxfgCfg(int pid, double x, double amu, double z);

        double Cjxfqqp(int pid, double x, double amu, double z);
        double CjxfqqpCfg(int pid, double x, double amu, double z) {return 0;};

        double Cjxfqq(int pid, double x, double amu, double z);
        double CjxfqqCfg(int pid, double x, double amu, double z) {return 0;};

        double Cjxfgg(int pid, double x, double amu, double z);
        double CjxfggCfg(int pid, double x, double amu, double z) {return 0;};

        double Splitting(int pid, double x, double amu);
        double Split(int pid, double x, double amu, double z);
        double Split2(double x);

        double ResumAsy(double sB);

        double Rp(double var1, double var2) {return pow(q*q-var1,2)+pow(q*q-var2,2);};
        double Rm(double var1, double var2) {return pow(q*q-var1,2)-pow(q*q-var2,2);};
		void PrintXSect(){std::cout << q << "\t" << qT << "\t" << y << "\t" << xSect << "\t" << pert << "\t" << asym << std::endl;};

    protected:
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
        double q, qT, y;
        double xa, xb;
        double C1, C2, C3, C4;
        const double nptCut = 100;
        const double coupl = 0.5;

        const double aerr = 1E-16;
        const double rerr = 1E-16;
        const double serr = 1E-4;
        const int iacta = 2;
        const int iactb = 2;

        double qHold, qTHold, yHold;
        int iReset, iFrstrn;
        const int nbGrid = 20;
        static const int nbLoop = 100;
        const int polyo = 3;
        std::vector<double> bDep, bDepFac;
        double divary[nbLoop], divvec[nbLoop];
    
        std::vector<double> AVec, BVec;

        std::vector<double> FICIS(double b);
        double FIC(double b);
        double FIS(double b);

        void UniversalSud(int type, int nf) {return;};
        double bStar(double b) {return b/sqrt(1+pow(b/bMax,2));};
        double TR, beta1, beta2;

        double QMin, QMax, pteCut, yeCut, delrCut,ptnCut,ynCut;
        double qtMin, qtMax, MBoson, GamBoson;
        double bQT2, qt2Max, qtMXY, S, ybCut, yb;
        PartType PType = PartType::qq;
        const double p00=1,p02=-1.0*9.0/2.0/(8.0*8.0),p04=1.0*9.0*25.0*49.0/24.0/(pow(8,4));
        const double q01=-1.0/8.0,q03=9.0*25.0/6.0/pow(8.0,3);
};

class DY : public Process{
    public:
        static Process* Create() { return new DY(); }
        double FastCxfCxf(double sB) {return 0;};
        double GridCxfCxf(double sB) {return 0;};
        double FullCxfCxf(double sB) {return 0;};
        double PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt);
        double PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt);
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
        static Process* Create() { return new Wpm(); }
        double FastCxfCxf(double sB) {return 0;};
        double GridCxfCxf(double sB) {return 0;};
        double FullCxfCxf(double sB) {return 0;};
        double PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {return 0;};
        double PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {return 0;};
        double PS(double * momentum) {return 0;};
        double ME(double * momentum, Settings* s) {return 0;};
        void setNDim() {return;};
        int getNDim() {return 0;};
        double METest(){return 0;};
};

class Wp : public Wpm{
    public:
        static Process* Create() { return new Wp(); }
        double FastCxfCxf(double sB) {return 0;};
        double GridCxfCxf(double sB) {return 0;};
        double FullCxfCxf(double sB) {return 0;};
        double PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {return 0;};
        double PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {return 0;};
        double PS(double * momentum) {return 0;};
        double ME(double * momentum, Settings* s) {return 0;};
        void setNDim() {return;};
        int getNDim() {return 0;};
        double METest(){return 0;};
};

class Wm : public Wpm{
    public:
        static Process* Create() { return new Wm(); }
        double FastCxfCxf(double sB) {return 0;};
        double GridCxfCxf(double sB) {return 0;};
        double FullCxfCxf(double sB) {return 0;};
        double PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {return 0;};
        double PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {return 0;};
        double PS(double * momentum) {return 0;};
        double ME(double * momentum, Settings* s) {return 0;};
        void setNDim() {return;};
        int getNDim() {return 0;};
        double METest(){return 0;};
};

class Higgs : public Process{
    public:
        static Process* Create() { return new Higgs(); }
        double FastCxfCxf(double sB) {return 0;};
        double GridCxfCxf(double sB) {return 0;};
        double FullCxfCxf(double sB) {return 0;};
        double PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {return 0;};
        double PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {return 0;};
        double PS(double * momentum) {return 0;};
        double ME(double * momentum, Settings* s) {return 0;};
        void setNDim() {return;};
        int getNDim() {return 0;};
        double METest(){return 0;};
};

class ZU : public Process{
    public:
        static Process* Create() { return new ZU(); }
        double FastCxfCxf(double sB) {return 0;};
        double GridCxfCxf(double sB) {return 0;};
        double FullCxfCxf(double sB) {return 0;};
        double PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {return 0;};
        double PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {return 0;};
        double PS(double * momentum) {return 0;};
        double ME(double * momentum, Settings* s) {return 0;};
        void setNDim() {return;};
        int getNDim() {return 0;};
        double METest(){return 0;};
};

class ZD : public Process{
    public:
        static Process* Create() { return new ZD(); }
        double FastCxfCxf(double sB) {return 0;};
        double GridCxfCxf(double sB) {return 0;};
        double FullCxfCxf(double sB) {return 0;};
        double PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {return 0;};
        double PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {return 0;};
        double PS(double * momentum) {return 0;};
        double ME(double * momentum, Settings* s) {return 0;};
        void setNDim() {return;};
        int getNDim() {return 0;};
        double METest(){return 0;};
};

class Z0 : public Process{
    public:
        static Process* Create() { return new Z0(); }
        double FastCxfCxf(double sB) {return 0;};
        double GridCxfCxf(double sB) {return 0;};
        double FullCxfCxf(double sB) {return 0;};
        double PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {return 0;};
        double PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {return 0;};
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
        static Process* Create() { return new H0(); }
        double FastCxfCxf(double sB) {return 0;};
        double GridCxfCxf(double sB) {return 0;};
        double FullCxfCxf(double sB) {return 0;};
        double PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {return 0;};
        double PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {return 0;};
        double PS(double * momentum) {return 0;};
        double ME(double * momentum, Settings* s) {return 0;};
        void setNDim() {return;};
        int getNDim() {return 0;};
        double METest(){return 0;};
};

class HJ : public Process{
    public:
        static Process* Create() { return new HJ(); }
        double FastCxfCxf(double sB) {return 0;};
        double GridCxfCxf(double sB) {return 0;};
        double FullCxfCxf(double sB) {return 0;};
        double PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {return 0;};
        double PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {return 0;};
        double PS(double * momentum) {return 0;};
        double ME(double * momentum, Settings* s) {return 0;};
        void setNDim() {return;};
        int getNDim() {return 0;};
        double METest(){return 0;};
};

class AA : public Process{
    public:
        static Process* Create() { return new AA(); }
        double FastCxfCxf(double sB) {return 0;};
        double GridCxfCxf(double sB) {return 0;};
        double FullCxfCxf(double sB) {return 0;};
        double PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {return 0;};
        double PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {return 0;};
        double PS(double * momentum) {return 0;};
        double ME(double * momentum, Settings* s) {return 0;};
        void setNDim() {return;};
        int getNDim() {return 0;};
        double METest(){return 0;};
};

class AG : public Process{
    public:
        static Process* Create() { return new AG(); }
        double FastCxfCxf(double sB) {return 0;};
        double GridCxfCxf(double sB) {return 0;};
        double FullCxfCxf(double sB) {return 0;};
        double PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {return 0;};
        double PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {return 0;};
        double PS(double * momentum) {return 0;};
        double ME(double * momentum, Settings* s) {return 0;};
        void setNDim() {return;};
        int getNDim() {return 0;};
        double METest(){return 0;};
};

class ZZ : public Process{
    public:
        static Process* Create() { return new ZZ(); }
        double FastCxfCxf(double sB) {return 0;};
        double GridCxfCxf(double sB) {return 0;};
        double FullCxfCxf(double sB) {return 0;};
        double PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {return 0;};
        double PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {return 0;};
        double PS(double * momentum) {return 0;};
        double ME(double * momentum, Settings* s) {return 0;};
        void setNDim() {return;};
        int getNDim() {return 0;};
        double METest(){return 0;};
};

class ZG : public Process{
    public:
        static Process* Create() { return new ZG(); }
        double FastCxfCxf(double sB) {return 0;};
        double GridCxfCxf(double sB) {return 0;};
        double FullCxfCxf(double sB) {return 0;};
        double PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {return 0;};
        double PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {return 0;};
        double PS(double * momentum) {return 0;};
        double ME(double * momentum, Settings* s) {return 0;};
        void setNDim() {return;};
        int getNDim() {return 0;};
        double METest(){return 0;};
};

class WW : public Process{
    public:
        static Process* Create() { return new WW(); }
        double FastCxfCxf(double sB) {return 0;};
        double GridCxfCxf(double sB) {return 0;};
        double FullCxfCxf(double sB) {return 0;};
        double PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {return 0;};
        double PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {return 0;};
        double PS(double * momentum) {return 0;};
        double ME(double * momentum, Settings* s) {return 0;};
        void setNDim() {return;};
        int getNDim() {return 0;};
        double METest(){return 0;};
};

class WPrime : public Process{
    public:
        static Process* Create() { return new WPrime(); }
        double FastCxfCxf(double sB) {return 0;};
        double GridCxfCxf(double sB) {return 0;};
        double FullCxfCxf(double sB) {return 0;};
        double PLumi1(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {return 0;};
        double PLumi2(double x1, double x2, double sh, double th, double uh, double amu, double Q, double Qt) {return 0;};
        double PS(double * momentum) {return 0;};
        double ME(double * momentum, Settings* s) {return 0;};
        void setNDim() {return;};
        int getNDim() {return 0;};
        double METest(){return 0;};
};
#endif
