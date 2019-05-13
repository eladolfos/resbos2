#ifndef PROCESS_HIGGS_HH
#define PROCESS_HIGGS_HH

#include "ResBos/Grid1D.hh"
#include "ResBos/Process.hh"

namespace ResBos {

enum class HiggsDecay {WW, ZZ, AA, ZA, GG, BB, TauTau, MuMu, SS, CC, TT, Width};

class Higgs : public Process {
    public:
        static std::unique_ptr<Process> Create(ResBos* resbos_, const IO::Settings &settings) {
            return std::unique_ptr<Higgs>(new Higgs(resbos_,settings));
        }

        static std::string GetName() {return "Higgs";}
        bool IsRegistered() {return registered;}
        void Initialize(const IO::Settings&);
        void InitializeMCFM();

        // Information about the calculation
        virtual Partons GetPartons(int i = 0) const;
        virtual int GetChannels() const {return nChannels;}
        virtual int GetResumAngular() const {return nResumAngular;}
        int GetNAngular() const {return nAngular;}
        virtual InitialState GetInitState() const {return initState;}
        virtual const std::vector<int>& PIDs() const {return pids;}

        // Information pertaining to the hard part and matrix element
        virtual int GetNDim() const {return nDim;}
        virtual int GetAlphasCoupling() const {return 2;}
        virtual double H1() const;
        virtual double H2(const double Q) const;
        virtual double H2(const int) const {return 0;}
        virtual double ME(std::vector<double>,std::vector<double>) const;
        virtual double GetCoupling(const double) const;
        virtual double CxFCxF(double,double,double,int) const;
        virtual double GetPhaseSpacePoint(double *x, std::vector<double>&,
                                          std::vector<FourVector>&) const;
        virtual double GetPert(double,double,double,double,double,double,double,double,int) const;

        // Function to generate an event to be passed to LHE
        virtual void MakeEvent(Event&, const std::vector<FourVector>&);

    private:
        // Factory variables
        Higgs(ResBos*, const IO::Settings &);
        static bool registered;

        // Perturbative functions
        double Amp2GG(double,double,double,double) const;
        double Amp2GQ(double,double,double,double) const;
        double Amp2QQ(double,double,double,double) const;

        // Process detail variables
        const int nChannels = 1, nAngular = 1, nResumAngular = 1;
        int nDim;
        const InitialState initState = InitialState::gg;
        HiggsDecay decay;        
        double MassCorrections(double) const;
        double BrH2AA(double) const;

        std::map<HiggsDecay,Utility::Grid1D> BrHGrid;

        // Particles produced
        std::vector<int> pids;
};

/*
class HiggsJet : public Process {
    public:
        HiggsJet(ResBos*, const IO::Settings &);

        // Information about the calculation
        virtual Partons GetPartons(int i = 0) const;
        virtual int GetChannels() const;
        virtual InitialState GetInitState() const;

        // Information pertaining to the hard part and matrix element
        virtual int GetNDim() const;
        virtual double H1() const;
        virtual double H2(const double Q) const;
        virtual double H2(const int nf = 5) const;
        virtual double ME(std::vector<double>,std::vector<double>) const;
        virtual double GetCoupling(const double) const;
        virtual double CxFCxF(double,double,double,int) const;
        virtual double GetPhaseSpacePoint(double *x, const std::vector<double>&,
                                          std::vector<FourVector>&) const;

    private:
        // Factory variables

        double CAA_E[2],CAA_O[2],CZA_E[2],CZA_O[2],CZZ_E[2],CZZ_O[2];
};

class HiggsAssociated : public Process {
    public:
        HiggsAssociated(ResBos::ResBos*, const IO::Settings &);
        static Process* create(ResBos::ResBos* r, const IO::Settings &s) {
            return new HiggsAssociated(r,s);
        }

        // Information about the calculation
        virtual Partons GetPartons(int i = 0) const;
        virtual int GetChannels() const;
        virtual InitialState GetInitState() const;

        // Information pertaining to the hard part and matrix element
        virtual int GetNDim() const;
        virtual double H1() const;
        virtual double H2(const double Q) const;
        virtual double H2(const int nf = 5) const;
        virtual double ME(std::vector<double>,std::vector<double>) const;
        virtual double GetCoupling(const double) const;
        virtual double CxFCxF(double,double,double,int) const;
        virtual double GetPhaseSpacePoint(double *x, const std::vector<double>&,
                                          std::vector<FourVector>&) const;

    private:
        // Factory variables

        double CAA_E[2],CAA_O[2],CZA_E[2],CZA_O[2],CZZ_E[2],CZZ_O[2];
};

class HiggsW : public HiggsAssociated {
    public:
        HiggsW(ResBos::ResBos*, const IO::Settings &);
        static Process* create(ResBos::ResBos* r, const IO::Settings &s) {
            return new HiggsW(r,s);
        }

        // Information about the calculation
        virtual Partons GetPartons(int i = 0) const;
        virtual int GetChannels() const;
        virtual InitialState GetInitState() const;

        // Information pertaining to the hard part and matrix element
        virtual int GetNDim() const;
        virtual double H1() const;
        virtual double H2(const double Q = 0) const;
        virtual double ME(std::vector<double>,std::vector<double>) const;
        virtual double GetCoupling(const double) const;
        virtual double CxFCxF(double,double,double,int) const;
        virtual double GetPhaseSpacePoint(double *x, const std::vector<double>&,
                                          std::vector<FourVector>&) const;

    private:
        // Factory variables

        double CAA_E[2],CAA_O[2],CZA_E[2],CZA_O[2],CZZ_E[2],CZZ_O[2];
};

class HiggsZ : public HiggsAssociated {
    public:
        HiggsZ(ResBos::ResBos*, const IO::Settings &);
        static Process* create(ResBos::ResBos* r, const IO::Settings &s) {
            return new HiggsZ(r,s);
        }

        // Information about the calculation
        virtual Partons GetPartons(int i = 0) const;
        virtual int GetChannels() const;
        virtual InitialState GetInitState() const;

        // Information pertaining to the hard part and matrix element
        virtual int GetNDim() const;
        virtual double H1() const;
        virtual double H2(const double Q = 0) const;
        virtual double ME(std::vector<double>,std::vector<double>) const;
        virtual double GetCoupling(const double) const;
        virtual double CxFCxF(double,double,double,int) const;
        virtual double GetPhaseSpacePoint(double *x, const std::vector<double>&,
                                          std::vector<FourVector>&) const;

    private:
        // Factory variables

        double CAA_E[2],CAA_O[2],CZA_E[2],CZA_O[2],CZZ_E[2],CZZ_O[2];
};

class HiggsBbar : public Process {
    public:
        HiggsBbar(ResBos::ResBos*, const IO::Settings &);
        static Process* create(ResBos::ResBos* r, const IO::Settings &s) {
            return new HiggsBbar(r,s);
        }

        // Information about the calculation
        virtual Partons GetPartons(int i = 0) const;
        virtual int GetChannels() const;
        virtual InitialState GetInitState() const;

        // Information pertaining to the hard part and matrix element
        virtual int GetNDim() const;
        virtual double H1() const;
        virtual double H2(const double Q = 0) const;
        virtual double ME(std::vector<double>,std::vector<double>) const;
        virtual double GetCoupling(const double) const;
        virtual double CxFCxF(double,double,double,int) const;
        virtual double GetPhaseSpacePoint(double *x, const std::vector<double>&,
                                          std::vector<FourVector>&) const;

    private:
        // Factory variables

        double CAA_E[2],CAA_O[2],CZA_E[2],CZA_O[2],CZZ_E[2],CZZ_O[2];
};
*/
}

#endif
