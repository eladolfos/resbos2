#ifndef RESBOS_HH
#define RESBOS_HH

#include <functional>
#include <vector>

#include "ResBos/Enums.hh"

namespace Beam {
    class Beam;
}

namespace IO {
    class Settings;
}

namespace ResBos {

class Calculation;
class Process;

class ResBos {
    public:
        // ResBos constructors and destructors
        ResBos() {};
        virtual ~ResBos() {};

        // ResBos driver functions
        virtual std::function<double(double*, double)> GetXSect() const {
            std::function<double(double*,double)> x; return x;}
        virtual double XSect(double*, double) const{return 0;};

        // Process interface
        virtual void SetProcess(Process* p) {process = p;}
        virtual Process* GetProcess() const {return process;} 
        virtual double GetH(int,double) const{return 0;}; 
        virtual double GetH1() const{return 0;}; 
        virtual double GetH2(const int nf = 5, const double q = 0) const {return 0;}
        virtual double ME(const std::vector<double>, const std::vector<double>) const {return 0;}
        virtual double GetCoupling(const double q) const {return 0;}
        virtual double GetCxFCxF(const double q, const double x1, const double x2) const {
            return 0;}

        // Setting interface
        virtual void SetSettings(IO::Settings* s) {settings = s;}
        virtual IO::Settings* GetSettings() const {return settings;}
        template<typename T> T GetSetting(std::string key) const {return T();}
        virtual bool KeyExists(const std::string key) const {return true;}

        // Beam interface
        virtual double GetECM() const {return 0;}
        virtual double GetAlpi(const double Q) const {return 0;}
        virtual double GetNF(const double Q) const {return 0;}
        virtual void SetBeams(std::pair<Beam::Beam*,Beam::Beam*> b) {beams = b;}
        virtual std::pair<Beam::Beam*, Beam::Beam*> GetBeams() const {return beams;} 

        // Calculation interface
        virtual double GetA1() const {return 0;}
        virtual double GetA2(int nf) const {return 0;}
        virtual double GetA3(int nf) const {return 0;} 
        virtual double GetB1(int nf) const {return 0;} 
        virtual double GetB2(int nf) const {return 0;} 
        virtual double GetB3(int nf) const {return 0;} 
        virtual void SetCalculation(Calculation* c) {calc = c;}
        virtual Calculation* GetCalculation() const {return calc;} 
        virtual Scheme GetScheme() const {return Scheme::CFG;}
        virtual std::vector<double> GetCalc(double q, double qt, double y) const {
            std::vector<double> x; return x;}

    private:
        IO::Settings* settings; 
        Process* process;
        std::pair<Beam::Beam*,Beam::Beam*> beams;
        Calculation* calc;
};

}

#endif
