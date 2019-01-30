#ifndef PROCESS_WPM_HH
#define PROCESS_WPM_HH

#include "ResBos/Process.hh"

namespace ResBos {

class Wpm : public Process {
    public:
        void Initialize(const IO::Settings&);
        void InitializeMCFM() {return;};

        // Information about the calculation
        virtual int GetChannels() const {return nChannels;}
        virtual InitialState GetInitState() const {return initState;}
        int GetNAngular() const {return nAngular;}
        virtual const std::vector<int>& PIDs() const {return pids;}

        // Information pertaining to the hard part and matrix element
        virtual int GetNDim() const {return nDim;}
        virtual double H1() const;
        virtual double H2(const double Q) const;
        virtual double H2(const int nf = 5) const;
        virtual double ME(std::vector<double>,std::vector<double>) const;
        virtual double GetCoupling(const double) const {return coupling;}
        virtual double CxFCxF(double,double,double,int) const;
        virtual double GetPhaseSpacePoint(double *x, std::vector<double>&,
                                          std::vector<FourVector>&) const;
        virtual double GetPert(double,double,double,double,double,double,double,double,int) const;

        // Function to generate an event to be passed to LHE
        virtual void MakeEvent(Event&, const std::vector<FourVector>&) = 0;

    protected:
        // Factory variables
        Wpm(ResBos*,const IO::Settings&);

        // Perturbative functions
        double Amp2QQ(double,double,double,double,double,int) const;
        double Amp2GQ(double,double,double,double,double,int) const;

        const int nChannels = 1, nDim = 5, nAngular = 5;
        double coupling;
        const InitialState initState = InitialState::qq;

        double fL2;
        int sign;
        std::vector<int> pids;
};

class WPlus : public Wpm {
    public:
        static std::unique_ptr<Process> Create(ResBos* resbos_, const IO::Settings &settings) {
            return std::unique_ptr<WPlus>(new WPlus(resbos_,settings));
        }

        static std::string GetName() {return "WPlus";}
        bool IsRegistered() {return registered;}

        // Information about the calculation
        virtual Partons GetPartons(int i = 0) const;
        virtual InitialState GetInitState() const {return initState;}

        // Function to generate an event to be passed to LHE
        virtual void MakeEvent(Event&, const std::vector<FourVector>&);

    private:
        // Factory variables
        WPlus(ResBos* resbos_, const IO::Settings& settings) : Wpm(resbos_,settings) {
            name = "WPlus";
            sign = 1;
            pids = {24,-11,12};
        };
        static bool registered;

        double CAA_E[2],CAA_O[2],CZA_E[2],CZA_O[2],CZZ_E[2],CZZ_O[2];
};

class WMinus : public Wpm {
    public:
        static std::unique_ptr<Process> Create(ResBos* resbos_, const IO::Settings &settings) {
            return std::unique_ptr<WMinus>(new WMinus(resbos_,settings));
        }

        static std::string GetName() {return "WMinus";}
        bool IsRegistered() {return registered;}

        // Information about the calculation
        virtual Partons GetPartons(int i = 0) const;

        // Function to generate an event to be passed to LHE
        virtual void MakeEvent(Event&, const std::vector<FourVector>&);

    private:
        // Factory variables
        WMinus(ResBos* resbos_, const IO::Settings& settings) : Wpm(resbos_,settings) { 
            name = "WMinus";
            sign = -1;
            pids = {-24,11,-12};
        };
        static bool registered;

        double CAA_E[2],CAA_O[2],CZA_E[2],CZA_O[2],CZZ_E[2],CZZ_O[2];
};

}

#endif
