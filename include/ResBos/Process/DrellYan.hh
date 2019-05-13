#ifndef PROCESS_DRELLYAN_HH
#define PROCESS_DRELLYAN_HH

#include "ResBos/Process.hh"

namespace ResBos {

class DrellYan : public Process {
    public:
        static std::unique_ptr<Process> Create(ResBos* resbos_, const IO::Settings &settings) {
            return std::unique_ptr<DrellYan>(new DrellYan(resbos_,settings));
        }

        static std::string GetName() {return "DrellYan";}
        bool IsRegistered() {return registered;}
        void Initialize(const IO::Settings&);
        void InitializeMCFM();

        // Information about the calculation
        virtual Partons GetPartons(int i = 0) const;
        virtual int GetChannels() const {return nChannels;}
        int GetNAngular() const {return nAngular;}
        int GetResumAngular() const {return nResumAngular;}
        virtual InitialState GetInitState() const {return initState;}
        virtual const std::vector<int>& PIDs() const {return pids;}

        // Information pertaining to the hard part and matrix element
        virtual int GetNDim() const {return nDim;}
        virtual int GetAlphasCoupling() const {return 0;}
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
        virtual void MakeEvent(Event&, const std::vector<FourVector>&);

    protected:
        // Factory variables
        DrellYan(ResBos*,const IO::Settings&);
        static bool registered;

        // Perturbative functions
        double Amp2QQ(double,double,double,double,double,int) const;
        double Amp2GQ(double,double,double,double,double,int) const;

        const int nChannels = 2, nDim = 5, nAngular = 5, nResumAngular = 2;
        const double coupling = 0.5;
        const InitialState initState = InitialState::qq;

        double CAA_E[2],CAA_O[2],CZA_E[2],CZA_O[2],CZZ_E[2],CZZ_O[2];

        // Particles produced
        const std::vector<int> pids{23,11,-11};
};

class ZU : public DrellYan {
    public:
        static std::unique_ptr<Process> Create(ResBos* resbos_, const IO::Settings &settings) {
            return std::unique_ptr<ZU>(new ZU(resbos_,settings));
        }

        static std::string GetName() {return "ZU";}
        bool IsRegistered() {return registered;}

        // Information about the calculation
        virtual Partons GetPartons(int i = 0) const;
        int GetChannels() const {return nChannels;}

        // Information pertaining to the hard part and matrix element
        virtual double CxFCxF(double,double,double,int) const;

    private:
        // Factory variables
        ZU(ResBos* resbos_, const IO::Settings& settings) : DrellYan(resbos_, settings) {
            name = "ZU";
        };
        static bool registered;

        const int nChannels = 1;
};

class ZD : public DrellYan {
    public:
        static std::unique_ptr<Process> Create(ResBos* resbos_, const IO::Settings &settings) {
            return std::unique_ptr<ZD>(new ZD(resbos_,settings));
        }

        static std::string GetName() {return "ZD";}
        bool IsRegistered() {return registered;}

        // Information about the calculation
        virtual Partons GetPartons(int i = 0) const;
        int GetChannels() const {return nChannels;}

        // Information pertaining to the hard part and matrix element
        virtual double CxFCxF(double,double,double,int) const;

    private:
        // Factory variables
        ZD(ResBos* resbos_, const IO::Settings& settings) : DrellYan(resbos_, settings) {
            name = "ZD";
        };
        static bool registered;

        const int nChannels = 1;
};

class A0 : public Process {
    public:
        static std::unique_ptr<Process> Create(ResBos* resbos_, const IO::Settings &settings) {
            return std::unique_ptr<A0>(new A0(resbos_,settings));
        }

        static std::string GetName() {return "A0";}
        bool IsRegistered() {return registered;}
        void Initialize(const IO::Settings&);
        void InitializeMCFM() {return;};

        // Information about the calculation
        virtual int GetAlphasCoupling() const {return 0;}
        virtual Partons GetPartons(int i = 0) const;
        virtual int GetChannels() const {return nChannels;}
        int GetNAngular() const {return nAngular;}
        int GetResumAngular() const {return nResumAngular;}
        virtual InitialState GetInitState() const {return initState;}
        virtual const std::vector<int>& PIDs() const {return pids;}

        // Information pertaining to the hard part and matrix element
        virtual int GetNDim() const {return nDim;}
        virtual double H1() const;
        virtual double H2(const double Q) const;
        virtual double H2(const int nf = 5) const;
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
        A0(ResBos* resbos_, const IO::Settings& settings);
        static bool registered;

        // Perturbative functions
        double Amp2QQ(double,double,double,double,double,int) const;
        double Amp2GQ(double,double,double,double,double,int) const;

        const int nChannels = 1, nDim = 5, nAngular = 5, nResumAngular = 2;
        const double coupling = 0.5;
        const InitialState initState = InitialState::qq;

        double C_E[2],C_O[2];
        double alpha(double) const; 
        const std::map<int,double> charge = {
            {1,1.0/9.0},
            {2,4.0/9.0},
            {3,1.0/9.0},
            {4,4.0/9.0},
            {5,1.0/9.0}
        };

        // Particles produced
        const std::vector<int> pids{22,11,-11};
};

class Z0 : public Process {
    public:
        static std::unique_ptr<Process> Create(ResBos* resbos_, const IO::Settings &settings) {
            return std::unique_ptr<Z0>(new Z0(resbos_,settings));
        }

        static std::string GetName() {return "Z0";}
        bool IsRegistered() {return registered;}
        void Initialize(const IO::Settings&);
        void InitializeMCFM() {return;};

        // Information about the calculation
        virtual int GetAlphasCoupling() const {return 0;}
        virtual Partons GetPartons(int i = 0) const;
        virtual int GetChannels() const {return nChannels;}
        int GetNAngular() const {return nAngular;}
        int GetResumAngular() const {return nResumAngular;}
        virtual InitialState GetInitState() const {return initState;}
        virtual const std::vector<int>& PIDs() const {return pids;}
        double Charge(int,int) const;

        // Information pertaining to the hard part and matrix element
        virtual int GetNDim() const {return nDim;}
        virtual double H1() const;
        virtual double H2(const double Q) const;
        virtual double H2(const int nf = 5) const;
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
        Z0(ResBos* resbos_, const IO::Settings& settings);
        static bool registered;

        // Perturbative functions
        double Amp2QQ(double,double,double,double,double,int) const;
        double Amp2GQ(double,double,double,double,double,int) const;

        const int nChannels = 1, nDim = 5, nAngular = 5, nResumAngular = 2;
        const double coupling = 0.5;
        const InitialState initState = InitialState::qq;

        double C_E[2],C_O[2];
        std::map<int,double> ZFFA, ZFFV;

        // Particles produced
        const std::vector<int> pids{23,11,-11};
};

}

#endif
