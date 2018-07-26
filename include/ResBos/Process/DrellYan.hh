#ifndef PROCESS_DRELLYAN_HH
#define PROCESS_DRELLYAN_HH

#include "ResBos/Process.hh"

namespace Process {

class DrellYan : public Process {
    public:
        static std::unique_ptr<Process> Create() {
            return std::unique_ptr<DrellYan>(new DrellYan());
        }

        static std::string GetName() {return "DrellYan";}
        bool IsRegistered() {return registered;}
        void Initialize(ResBos::ResBos*, const IO::Settings&);

        // Information about the calculation
        virtual Partons GetPartons(int i = 0) const;
        virtual int GetChannels() const {return nChannels;}
        virtual InitialState GetInitState() const {return initState;}

        // Information pertaining to the hard part and matrix element
        virtual int GetNDim() const {return nDim;}
        virtual double H1() const;
        virtual double H2(const int nf = 5, const double Q = 0) const;
        virtual double ME(std::vector<double>,std::vector<double>) const;
        virtual double GetCoupling(const double) const {return coupling;}
        virtual double CxFCxF(double,double,double,int) const;

    protected:
        // Factory variables
        DrellYan();
        static bool registered;

        const int nChannels = 2, nDim = 5;
        const double coupling = 0.5;
        const InitialState initState = InitialState::qq;

        double CAA_E[2],CAA_O[2],CZA_E[2],CZA_O[2],CZZ_E[2],CZZ_O[2];
};

class ZU : public DrellYan {
    public:
        static std::unique_ptr<Process> Create() {
            return std::unique_ptr<ZU>(new ZU());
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
        ZU() {};
        static bool registered;

        const int nChannels = 1;
};

class ZD : public DrellYan {
    public:
        static std::unique_ptr<Process> Create() {
            return std::unique_ptr<ZD>(new ZD());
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
        ZD() {};
        static bool registered;

        const int nChannels = 1;
};

class A0 : public Process {
    public:
        static std::unique_ptr<Process> Create() {
            return std::unique_ptr<A0>(new A0());
        }

        static std::string GetName() {return "A0";}
        bool IsRegistered() {return registered;}
        void Initialize(ResBos::ResBos*, const IO::Settings&);

        // Information about the calculation
        virtual Partons GetPartons(int i = 0) const;
        virtual int GetChannels() const {return nChannels;}
        virtual InitialState GetInitState() const {return initState;}

        // Information pertaining to the hard part and matrix element
        virtual int GetNDim() const {return nDim;}
        virtual double H1() const;
        virtual double H2(const int nf = 5, const double Q = 0) const;
        virtual double ME(std::vector<double>,std::vector<double>) const;
        virtual double GetCoupling(const double) const {return coupling;}
        virtual double CxFCxF(double,double,double,int) const;

    private:
        // Factory variables
        A0();
        static bool registered;

        const int nChannels = 2, nDim = 5;
        const double coupling = 0.5;
        const InitialState initState = InitialState::qq;

        double C_E[2],C_O[2];
};

class Z0 : public Process {
    public:
        static std::unique_ptr<Process> Create() {
            return std::unique_ptr<Z0>(new Z0());
        }

        static std::string GetName() {return "Z0";}
        bool IsRegistered() {return registered;}
        void Initialize(ResBos::ResBos*, const IO::Settings&);

        // Information about the calculation
        virtual Partons GetPartons(int i = 0) const;
        virtual int GetChannels() const;
        virtual InitialState GetInitState() const;

        // Information pertaining to the hard part and matrix element
        virtual int GetNDim() const;
        virtual double H1() const;
        virtual double H2(const int nf = 5, const double Q = 0) const;
        virtual double ME(std::vector<double>,std::vector<double>) const;
        virtual double GetCoupling(const double) const;
        virtual double CxFCxF(double,double,double,int) const;

    private:
        // Factory variables
        Z0();
        static bool registered;

        const int nChannels = 2, nDim = 5;
        const double coupling = 0.5;
        const InitialState initState = InitialState::qq;

        double CAA_E[2],CAA_O[2],CZA_E[2],CZA_O[2],CZZ_E[2],CZZ_O[2];
};

}

#endif
