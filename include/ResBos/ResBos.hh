#ifndef RESBOS_HH
#define RESBOS_HH

#include <functional>
#include <vector>
#include <memory>

#include "ResBos/Enums.hh"
#include "ResBos/FourVector.hh"

namespace Beam {
    class Beam;
}

namespace IO {
    class Settings;
}

namespace ResBos {

class Calculation;
class Process;
class Cuts;
class HistogramCollection;

class ResBos {
    public:
        // ResBos constructors and destructors
        ResBos();
        ResBos(IO::Settings*,Process*,Calculation*,std::pair<Beam::Beam*,Beam::Beam*>);
        virtual ~ResBos();

        // ResBos functions
        virtual std::function<double(double*, double)> GetXSect() const;
        virtual double XSect(double*, double) const;
        virtual void ToggleWrite() {writeHists_ = !writeHists_;}

        // Process interface
        virtual void SetProcess(std::shared_ptr<Process> p) {process = p;}
        virtual std::shared_ptr<Process> GetProcess() const {return process;} 
        virtual double H(const int&, const double&) const;

        // Setting interface
        virtual void SetSettings(IO::Settings* s);
        virtual IO::Settings* GetSettings() const {return settings;}

        // Beam interface
        virtual double GetECM() const;
        virtual void SetBeams(std::pair<Beam::Beam*,Beam::Beam*> b) {beams = b;}
        virtual std::pair<Beam::Beam*, Beam::Beam*> GetBeams() const {return beams;} 
        virtual double GetAlpi(double Q) const;
        virtual int GetNF(const double& Q) const;
        virtual std::string GetPDFName() const;
        virtual int GetISet() const;

        // Calculation interface
        virtual void SetCalculation(std::shared_ptr<Calculation> c) {calc = c;}
        virtual std::shared_ptr<Calculation> GetCalculation() const {return calc;} 

        // MCFM Interface pieces
        static ResBos& MCFMInstance();
        virtual bool SetupMCFMInterface(std::string);
        virtual double GetMatrixElement(double*) const;
        virtual void InitElectroweak(double mZ, double mW, double GF);

        // Histogram Interface
        virtual bool FinalizeHist(); 
        virtual bool SaveHists() const;

    private:
        // Helper functions for event generation
//        bool Cuts(const std::vector<FourVector>&) const;
        bool WriteHists() const;
//        bool FillHists(const std::vector<FourVector>&,const double&) const;

        // Variables
        bool writeHists_;
        IO::Settings* settings; 
        std::shared_ptr<Process> process;
        std::pair<Beam::Beam*,Beam::Beam*> beams;
        std::shared_ptr<Calculation> calc;
        std::unique_ptr<Cuts> cuts;
        std::unique_ptr<HistogramCollection> hists;
};

}

extern "C" {
    typedef ResBos::ResBos RESBOS;

    // Constructor
    RESBOS* CreateResbos(char*, size_t);

    // Destructor
    void DeleteResbos(RESBOS*);

    // Functions
    double MatrixElement(const RESBOS*, double*);
    void InitElectroweak(RESBOS*, double, double, double);
}

#endif
