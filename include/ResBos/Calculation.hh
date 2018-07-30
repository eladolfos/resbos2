#ifndef CALCULATION_HH
#define CALCULATION_HH

#include <vector>
#include <map>
#include <functional> 
#include <mutex>
#include <cmath>
#include <unordered_map>

#include "ResBos/Beam.hh"
#include "ResBos/Enums.hh"

namespace IO {
    class Settings;
}

namespace Utility {
    class Grid3D;
    class Grid2D;
    class PDF;
    class Hoppet;
}

class PhaseSpace;

namespace ResBos {
    typedef std::map<int,Utility::Grid3D*> MapGrid3D;
    class ResBos;
    
    class Calculation {
        public:
            // Initialize the ResBos class for preforming the calculations
            Calculation();
            Calculation(const IO::Settings&, ResBos*);
            void Setup(const IO::Settings&);
            void GridSetup(const IO::Settings&);
            virtual ~Calculation() = default;

            // Getters
            virtual inline int GetAsymOrder() const {return AsymOrder;}
            virtual inline int GetDeltaSigmaOrder() const {return DeltaSigmaOrder;}
            virtual inline int GetAOrder() const {return AOrder;}
            virtual inline int GetBOrder() const {return BOrder;}
            virtual inline int GetCOrder() const {return COrder;}
            virtual inline int GetHOrder() const {return HOrder;}
            virtual inline double GetA1() const {return A1;}
            virtual inline double GetA2(int nf) const {return A2[nf-3];}
            virtual inline double GetA3(int nf) const {return A3[nf-3];}
            virtual inline double GetB1(int nf) const {return B1[nf-3];}
            virtual inline double GetB2(int nf) const {return B2[nf-3];}
            virtual inline double GetB3(int nf) const {return B3[nf-3];}
            virtual inline double GetC1() const {return C1;}
            virtual inline double GetC2() const {return C2;}
            virtual inline double GetC3() const {return C3;}
            virtual inline double GetMuR() const {return muR;}
            virtual inline double GetMuF() const {return muR;}
            virtual inline Scheme GetScheme() const {return scheme;}
            virtual std::vector<Conv> GetNeededConvs() const = 0;
            virtual std::vector<double> GetPoint(double,double,double);
//            virtual std::pair<Beam::BDFMap,Beam::BDFMap> CalcMap(int, int, double, double, double) const;
//            virtual double GetConvolution(int hadron, int pid, double x, double Q, Conv c) const;

            // Setters
            virtual inline void SetAsymOrder(int order) {AsymOrder = order;}
            virtual inline void SetDeltaSigmaOrder(int order) {DeltaSigmaOrder = order;}
            virtual inline void SetAOrder(int AOrder) {this -> AOrder = AOrder;}
            virtual inline void SetBOrder(int BOrder) {this -> BOrder = BOrder;}
            virtual inline void SetCOrder(int COrder) {this -> COrder = COrder;}
            virtual inline void SetHOrder(int HOrder) {this -> HOrder = HOrder;}
            virtual inline void SetC1(double C1) {this -> C1 = C1;}
            virtual inline void SetC2(double C2) {this -> C2 = C2;}
            virtual inline void SetC3(double C3) {this -> C3 = C3;}
            virtual inline void SetMuR(double muR) {this -> muR = muR;}
            virtual inline void SetMuF(double muF) {this -> muF = muF;}
            virtual inline void SetResumScales(double C1, double C2, double C3) {
                SetC1(C1); SetC2(C2); SetC3(C3);
            }
            virtual inline void SetScales(double C1, double C2, double C3, double muR, double muF) {
                SetResumScales(C1,C2,C3); SetMuR(muR); SetMuF(muF);
            }
            virtual inline void SetScheme(Scheme s) {scheme = s;}

            // Other
            virtual double GetYMax(double,double);
            virtual double GetYMax(double);
            //virtual std::function<double(double*,double)> GetXSect();
            //virtual double XSect(double*,double);
            virtual std::vector<double> GetCalc(double,double,double) = 0;
            virtual void GridGen();

            // Selector for different calculation types
            typedef std::unordered_map<std::string,void*> registryMap;

            static registryMap & registry(){
                static registryMap impl;
                return impl;
            }
            template<typename ...T>
            static Calculation *Instantiate(std::string const &name, T&&...args) {
                auto it = registry().find(name);
                if(it == registry().end()) return 0;
                typedef Calculation* (*createType)(T...);
                auto createFun = reinterpret_cast<createType>(it->second);
                return createFun(args...);
            }

        protected:
            //double H(const int, const double);
            std::vector<double> qVals, qTVals, yVals;
            GridType gType; 
            MapGrid3D grid;
            ResBos *resbos;

        private:
            Scheme scheme;
            int AsymOrder, DeltaSigmaOrder;
            double C1, C2, C3, muR, muF;
            int AOrder, BOrder, COrder, HOrder;
            double A1;
            std::vector<double> A2, A3, B1, B2, B3;
            double qMin, qMax, qTMin, qTMax, yMin, yMax;
    };

    struct Registrar {
        template<typename F>
        Registrar(std::string name, F func) {
            Calculation::registry()[name] = reinterpret_cast<void*>(func);
        }
    };
}

#endif
