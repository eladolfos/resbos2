#ifndef PROCESS_WPM_HH
#define PROCESS_WPM_HH

#include "ResBos/Process.hh"

namespace ResBos {

class Wpm : public Process {
    public:
        Wpm(ResBos::ResBos*, const IO::Settings &);
        static Process* create(ResBos::ResBos* r, const IO::Settings &s) {
            return new Wpm(r,s);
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

class WPlus : public Wpm {
    public:
        WPlus(ResBos::ResBos*, const IO::Settings &);
        static Process* create(ResBos::ResBos* r, const IO::Settings &s) {
            return new WPlus(r,s);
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

class WMinus : public Wpm {
    public:
        WMinus(ResBos::ResBos*, const IO::Settings &);
        static Process* create(ResBos::ResBos* r, const IO::Settings &s) {
            return new WMinus(r,s);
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

}

#endif
