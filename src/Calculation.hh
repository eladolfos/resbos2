#ifndef CALCULATION_HH
#define CALCULATION_HH

#include <vector>
#include <map>
#include <functional> 

#include "Enums.hh"

namespace Process {
    class Process;
}

namespace IO {
    class Settings;
}

namespace Utility {
    class Grid2D;
    class PDF;
    class Hoppet;
}

namespace ResBos {

    typedef std::map<int,Utility::Grid2D*> ConvGrid;
    typedef std::map<ConvValues,double> ConvMap;
    
    class ResBos {
        public:
            // Initialize the ResBos class for preforming the calculations
            ResBos(const IO::Settings &s, Process::Process *p);

            // Getters
            int GetAOrder() {return AOrder;}
            int GetBOrder() {return BOrder;}
            int GetCOrder() {return COrder;}
            int GetHOrder() {return HOrder;}
            double GetA1() {return A1;}
            double GetA2(int nf) {return A2[nf];}
            double GetA3(int nf) {return A3[nf];}
            double GetB1(int nf) {return B1[nf];}
            double GetB2(int nf) {return B2[nf];}
            double GetB3(int nf) {return B3[nf];}
            Utility::PDF* GetPDF() {return pdf;}
            Utility::Hoppet* GetHoppet() {return hoppet;}

            // Setters
            void SetAOrder(int AOrder) {this -> AOrder = AOrder;}
            void SetBOrder(int BOrder) {this -> BOrder = BOrder;}
            void SetCOrder(int COrder) {this -> COrder = COrder;}
            void SetHOrder(int HOrder) {this -> HOrder = HOrder;}
            void SetPDF(Utility::PDF* pdf) {this -> pdf = pdf;}
            void SetHoppet(Utility::Hoppet* hoppet) {this -> hoppet = hoppet;}
            void SetC1(double C1) {this -> C1 = C1;}
            void SetC2(double C2) {this -> C2 = C2;}
            void SetC3(double C3) {this -> C3 = C3;}
            void SetMuR(double muR) {this -> muR = muR;}
            void SetMuF(double muF) {this -> muF = muF;}
            void SetResumScales(double C1, double C2, double C3) {
                SetC1(C1); SetC2(C2); SetC3(C3);
            }
            void SetScales(double C1, double C2, double C3, double muR, double muF) {
                SetResumScales(C1,C2,C3); SetMuR(muR); SetMuF(muF);
            }

            // Other
            double GetYMax(double,double);
            std::function<double(double*,double)> GetXSect();
            virtual double XSect(double*,double);

        protected:
            Utility::PDF *pdf;
            Utility::Hoppet *hoppet;
            Process::Process *process;

        private:
            int C1, C2, C3, muR, muF;
            int AOrder, BOrder, COrder, HOrder;
            double A1;
            std::vector<double> A2, A3, B1, B2, B3;
    };
}

#endif
