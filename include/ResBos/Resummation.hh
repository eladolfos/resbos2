#ifndef RESUMMATION_HH
#define RESUMMATION_HH 

#include <vector>
#include <cmath>

#include "ResBos/Calculation.hh"
#include "ResBos/Enums.hh"
#include "ResBos/Utility.hh"

#ifdef FITTING
#include "ResBos/Grid3D.hh"
#endif

namespace IO {
    class Settings;
}

namespace ResBos {
    typedef std::vector<std::pair<int,int>> Partons;
    class Process;
    class ResBos;

    // Contain the first n zeroes of the Bessel funciton, plus the origin
    const std::vector<double> besselZero = {
                 0, 2.4048256, 5.5200781, 8.6537279,11.7915344,14.9309177,18.0710640,
        21.2116366,24.3524715,27.4934791,30.6346065,33.7758202,36.9170984,40.0584258,
        43.1997917,46.3411884,49.4826099,52.6240518,55.7655108,58.9069839,62.0484692,
        65.1899648,68.3314693,69.9022245,73.6145006,77.7560256,80.8975559,84.0390908,
        87.1806298,90.3221726,93.4637188,96.6052680,99.7468199,102.888374,106.029931,
        109.171490,112.313050,115.454613,118.596177,121.737742,124.879309,128.020877,
        131.162446,134.304017,137.445588,140.587160,143.728734,146.870308,150.011883,
        153.153458,156.295034,159.436611,162.578189,165.719767,168.861345,172.002924,
        175.144504,178.286084,181.427665,184.569246,187.710827};
    const int nBesselJ = besselZero.size();

    class Resummation : virtual public Calculation {
        public:
            // Initialize Resummation class
            static std::unique_ptr<Calculation> Create() {
                return std::unique_ptr<Resummation>(new Resummation());
            }
            void Initialize(IO::Settings*, std::shared_ptr<ResBos>);

            static std::string GetName() {return "Resummation";}
            std::vector<Conv> GetNeededConvs() const;
            bool IsRegistered() {return registered;}

            // public function to get the result of the resummation calculation at a fixed
            // value of Q, qt, and y
            virtual std::vector<double> GetCalc(double,double,double);
//            virtual Grid3D GridGen();
            virtual void BSpacePlot(double,double);

            // Setters
            void SetNonPert(const NonPertEnum iNonPert_) {iNonPert = iNonPert_;}
            void SetNonPertCoefficients(const std::vector<double> g_) {g = g_;}      
            void SetBMax(const double bMax_) {bMax = bMax_;}
            void SetQ0(const double Q0_) {Q0 = Q0_;}

            double FTransform(const double,const double,const double,
                    const double,const double,const int) const;
            std::vector<double> FTransformVec(const double eta, const double Q, const double qt, 
                    const double x1, const double x2) const;

        protected:
            Resummation() {ogata = std::unique_ptr<Utility::OgataQuad>(new Utility::OgataQuad(1e-3));}
            static bool registered;

        private:
            // Private functions
            double FTransformHigh(const double,const double,const double,
                    const double,const double,const int) const;
            double Sudakov(const double,const double) const;
            double SudInt(const double,const double) const;
            double CxFCxF(const double,const double,const double,const int) const;
            double NonPert(const double,const double,const double,const double) const;
            double FTAsym(double,double,double,double,double,int) const;
            std::vector<double> FICIS(double,double,double,double,double,int) const;
            double FIC(double,double,double,double,double,int) const;
            double FIS(double,double,double,double,double,int) const;
            inline double GetBStar(const double b, const double mui=bMax) const 
                {return b/sqrt(1+pow(b/mui,2));}
            double GetA(const int,const double,const double) const;
            double GetB(const int,const double,const double,const double) const;

            // Static private variables
            static constexpr double p00=1.0,p02=-1.0/9.0/2.0/(8.0*8.0),p04=9.0*25.0*49.0/24.0/pow(8.0,4);
            static constexpr double q01=-1.0/8.0,q03=9.0*25.0/6.0/pow(8.0,3);
            static constexpr double sudErr=1E-4;
            std::unique_ptr<Utility::OgataQuad> ogata;

        protected:
            // Protected variables
            NonPertEnum iNonPert;
            std::vector<double> g;
            static double bMax, Q0;

        // Functions and variables for Non-pert fitting only
        #ifdef FITTING
        public:
            void GenerateBGrid(std::vector<double>,std::vector<double>,std::vector<double>);    
            Utility::Grid3D* GetBGrid() const {return sudCxFCxFGrid;}
            void SetBGrid(Utility::Grid3D* grid) {sudCxFCxFGrid = grid;}
            void SetupBGrid(std::vector<double>,std::vector<double>);
        private:
            double FTransformFit(double,double,double,double,double);
            double SudCxFCxFInterp(double,double,double);
            Utility::Grid3D* sudCxFCxFGrid;
            std::map<std::vector<double>,double> PertTerms;
        #endif
    };

}

#endif
