#ifndef PROCESS_H
  #define PROCESS_H

#include <stdint.h>
#include <iostream>
#include <algorithm>
#include <cmath>
#include <map>
#include <vector>

#include "settings.h"
#include "particle.h"
#include "grid.h"
#include "error.h"

// Random number generator created inline to speed up large number of function calls
inline uint64_t next(uint64_t x) {
    x ^= x >> 12;
    x ^= x << 25;
    x ^= x >> 27;

    return x * 2685821657736338717LL;
}//End next

class MGrid;

class Process
{
  public:
    int seed;
    virtual void test() =0;
    virtual void Setup(Settings* s) =0;
    virtual double PS(double * momentum) =0;
    virtual double ME(double * momentum, Settings* s) =0;
    virtual double XS(double * x, double wgt, MGrid* g) =0;
    bool cuts();
    virtual void setNDim() =0;
    virtual int getNDim() =0;
    void getGridPoint(MGrid *g);
    double scale(std::vector<double> P1, std::vector<double> P2);
    inline double rn() {
        uint64_t x=seed;
        seed++;
        return (double) next(x)/(pow(2,64)-1);
    }//End rn

    protected:
        double SigS, SigA, SigSD, SigAD, SigY[5];
        static const int NqTIntp = 4;
        static const int NYIntp = 4;
        static const int NQIntp = 4;
        double QMin, QMax, pteCut, yeCut, delrCut,ptnCut,ynCut;
        double qtMin, qtMax, MBoson, GamBoson;
        double bQT2, qt2Max, qtMXY, S, ybCut, yb;
        std::vector<double> QVec, QTVec;
        int iY, iYpiece, ndim;
        double what, Q, Etot;
        double x1, x2;
        int nPrimary, nSecondary;
        int iScale;
        std::vector<Particle> P;

        // Electroweak Parameters
        static const double Gmu = 1.16637E-5;
        static const double EwAlfa = 1.0/137.0359895;
        static const double EwAlfaMz = 1.0/128.937;
        static const double sw2EffMz = 0.231676;
};

typedef Process* (*CreateProcessFn) (void);

class ProcessFactory
{
  private:
    ProcessFactory();
    ProcessFactory(const ProcessFactory &) { }
    ProcessFactory &operator = (const ProcessFactory &) { return *this; }

    typedef std::map<std::string, CreateProcessFn> ProcessMap;
    ProcessMap m_ProcessMap;

  public:
    ~ProcessFactory() { m_ProcessMap.clear(); }
    
    static ProcessFactory *Get()
    {
      static ProcessFactory instance;
      return &instance;
    }
 
    void Register(const std::string &ProcessName, CreateProcessFn pfnCreate);
    Process *CreateProcess(const std::string &ProcessName);
};

class Wpm: public Process
{
    public:
        void test() { std::cout << "WPM" << std::endl; }
        void Setup(Settings *s) {return;}
        double ME(double * momentum, Settings* s) {return 1;}
        double PS(double * momentum) {return 1;}
        double XS(double * x, double wgt, MGrid* g) {return 1;}
        void setNDim() {return;}
        int getNDim() { return 11;}

        static Process* Create() { return new Wpm(); }
};

class DY: public Process
{
    public:
        void test() { std::cout << "DY" << std::endl; }
        void Setup(Settings *s);
        double ME(double * momentum, Settings* s) {return 1;}
        double ME(MGrid* g);
        double PS(double * momentum);
        double XS(double * x, double wgt, MGrid* g);
        void setNDim() { ndim = 4;}
        inline int getNDim() {return ndim; }
        inline static Process * Create() { return new DY(); }

    private:
        static double CAA[2], CZZ[2], CZA[2];
        static std::vector<double> angle, CM;
        int mode;
};

class Higgs: public Process
{
  public:
    void test() { std::cout << "HIGGS" << std::endl; }
        void Setup(Settings *s) {return;}
        double ME(double * momentum, Settings* s) {return 1;}
        double PS(double * momentum) {return 1;}
        double XS(double * x, double wgt, MGrid* g) {return 1;}
        void setNDim() {return;}
        int getNDim() { return 11;}

    static Process* Create() { return new Higgs(); }
};

class AA: public Process
{
  public:
    void test() { std::cout << "AA" << std::endl; }
        void Setup(Settings *s) {return;}
        double ME(double * momentum, Settings* s) {return 1;}
        double PS(double * momentum) {return 1;}
        double XS(double * x, double wgt, MGrid* g) {return 1;}
        void setNDim() {return;}
        int getNDim() { return 11;}

    static Process* Create() { return new AA(); }
};

class AG: public Process
{
  public:
    void test() { std::cout << "AG" << std::endl; }
        void Setup(Settings *s) {return;}
        double ME(double * momentum, Settings* s) {return 1;}
        double PS(double * momentum) {return 1;}
        double XS(double * x, double wgt, MGrid* g) {return 1;}
        void setNDim() {return;}
        int getNDim() { return 11;}

    static Process* Create() { return new AG(); }
};

class ZZ: public Process
{
  public:
    void test() { std::cout << "ZZ" << std::endl; }
        void Setup(Settings *s) {return;}
        double ME(double * momentum, Settings* s) {return 1;}
        double PS(double * momentum) {return 1;}
        double XS(double * x, double wgt, MGrid* g) {return 1;}
        void setNDim() {return;}
        int getNDim() { return 11;}

    static Process* Create() { return new ZZ(); }
};

class ZG: public Process
{
    public:
        void test() { std::cout << "ZG" << std::endl; }
        void Setup(Settings *s) {return;}
        double ME(double * momentum, Settings* s) {return 1;}
        double PS(double * momentum) {return 1;}
        double XS(double * x, double wgt, MGrid* g) {return 1;}
        void setNDim() {return;}
        int getNDim() { return 11;}

        static Process* Create() { return new ZG(); }
};

class WW: public Process
{
    public:
        void test() { std::cout << "WW" << std::endl; }
        void Setup(Settings *s) {return;}
        double ME(double * momentum, Settings* s) {return 1;}
        double PS(double * momentum) {return 1;}
        double XS(double * x, double wgt, MGrid* g) {return 1;}
        void setNDim() { return;}
        int getNDim() { return 11;}

        static Process* Create() { return new WW(); }
};


    
std::vector<double> BreitWigner(double QMin, double QMax, double M, double G, double* x);

std::vector<double> QTGen(int iY, double qtMax, double qtMXY, double qtMin, double* x);

double YMaximum(double S, double Q, double QT);


std::vector<double> FindY(std::vector<double> QVec,std::vector<double> Pq, std::vector<double> Px, std::vector<double> Pz);

void CStoLab(double Q, std::vector<double> angle, std::vector<double> CM, std::vector<double> Pq, std::vector<double> Px, std::vector<double> Py, std::vector<double> Pz, std::vector<double>& P1, std::vector<double>& P2);

inline double dot(std::vector<double> P1, std::vector<double> P2) {
    return -P1.at(0)*P2.at(0)-P1.at(1)*P2.at(1)-P1.at(2)*P2.at(2)+P1.at(3)*P2.at(3);
}

double pyalem(double Q2);

#endif
