#ifndef RESUMMATION_HH
#define RESUMMATION_HH 

#include <vector>
#include <cmath>

#include "Enums.hh"

namespace IO {
    class Settings;
}

namespace Process {
    class Process;
}

namespace ResBos {
    typedef std::vector<std::pair<int,int>> Partons;
    class ResBos;

    class Resummation : public ResBos {
        public:
            // Initialize Resummation class
            Resummation(const IO::Settings &s, Process::Process *p);
            static ResBos* Create(const IO::Settings &s, Process::Process *p) {return new Resummation(s,p);}
            std::vector<Conv> GetNeededConvs() const;

            // public function to get the result of the resummation calculation at a fixed
            // value of Q, qt, and y
            virtual std::vector<double> GetCalc(double,double,double);
//            virtual Grid3D GridGen();

            // Setters
            void SetNonPert(NonPertEnum iNonPert) {this -> iNonPert = iNonPert;}
            void SetNonPertCoefficients(std::vector<double> g) {this -> g = g;}      
            void SetBMax(double bMax) {this -> bMax = bMax;}

        private:
            // Private functions
            double FTransform(double,double,double,double,double,int);
            double Sudakov(double,double);
            double SudInt(double,double);
            double CxFCxF(double,double,double,int);
            double NonPert(double,double,double,double);
            double FTAsym(double,double,double,double,double,int);
            std::vector<double> FICIS(double,double,double,double,double,int);
            double FIC(double,double,double,double,double,int);
            double FIS(double,double,double,double,double,int);
            inline double GetBStar(double b) {return b/sqrt(1+pow(b/bMax,2));}
            double GetA(int,double,double) const;
            double GetB(int,double,double,double) const;

            // Private variables
            NonPertEnum iNonPert;
            std::vector<double> g;
            double bMax, Q0;

            // Static private variables
            static constexpr double p00=1.0,p02=-1.0/9.0/2.0/(8.0*8.0),p04=9.0*25.0*49.0/24.0/pow(8.0,4);
            static constexpr double q01=-1.0/8.0,q03=9.0*25.0/6.0/pow(8.0,3);
            static constexpr double sudErr=1E-4;
            
            // Factory variables
            static Registrar registrar;
    };
}

#endif
