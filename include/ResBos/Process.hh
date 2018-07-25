#ifndef PROCESS_HH
#define PROCESS_HH

#include <vector>
#include <unordered_map>

#include "ResBos/Enums.hh"
#include "ResBos/Beam.hh"

class Electroweak;
class PhaseSpace;

namespace IO {
    class Settings;
}

namespace ResBos {
    typedef std::vector<std::pair<int,int>> Partons;

    class Process {
        public:
            // General setup for the process class
            Process() {}
            
//            virtual Process* Clone() const = 0;
            void Initialize(const IO::Settings&, const std::pair<Beam,Beam>);

            // Information about the calculation
            virtual Electroweak* GetEW() const {return ew;}
            virtual PhaseSpace* GetPS() const {return ps;}
            virtual double ECM() const;
            virtual void InitPartons() = 0;
            virtual Partons GetPartons(int i = 0) const = 0;
            virtual int GetChannels() const {return nChannels;}
            virtual InitialState GetInitState() const {return initState;}
            virtual Beam GetBeam(int) const;
            virtual std::pair<Beam,Beam> GetBeams() const {return beams;}
            virtual double Alpi(double) const;
            virtual int NF(double) const;

            // Information containing to the hard part and matrix element
            virtual int GetNDim() const {return nDim;}
            virtual double H1() const {return 0;} 
            virtual double H2(const int nf = 5, const double Q = 0) const {return 0;}
            virtual double ME(std::vector<double>,std::vector<double>) = 0;
            virtual double MEIntegrated(double,std::vector<double>) = 0;
            virtual double GetCoupling(const double) {return 0.5;}
            virtual double CxFCxF(double,double,double,int) = 0;

            // Selector for different process types
            typedef std::unordered_map<std::string,void*> registryMap;
            virtual ~Process() = default;

            static registryMap & registry(){
                static registryMap impl;
                return impl;
            }
            template<typename ...T>
            static Process *Instantiate(std::string const &name, T&&...args) {
                auto it = registry().find(name);
                if(it == registry().end()) return 0;
                typedef Process* (*createType)(T...);
                auto createFun = reinterpret_cast<createType>(it->second);
                return createFun(args...);
            }

        protected:
            void Initialize(const IO::Settings &s);
            virtual void SetInitState() = 0;
            InitialState initState;
            int nChannels;
            int nDim;
            PhaseSpace* ps;
            Partons partons;

        private:
            Electroweak *ew;
            std::pair<Beam,Beam> beams;
    };

    struct ProcessRegistrar {
        template<typename F>
        ProcessRegistrar(std::string name, F func) {
            Process::registry()[name] = reinterpret_cast<void*>(func);
        }
    };

    class DrellYan : public Process {
        public:
            DrellYan(const IO::Settings &, const std::pair<Beam,Beam>);
            static Process* create(const IO::Settings &s, const std::pair<Beam,Beam> b) {return new DrellYan(s,b);}
//            virtual Process* Clone() const;
            virtual void InitPartons();
            virtual Partons GetPartons(int i = 0) const;
            virtual void SetInitState() {initState=InitialState::qq;}
            double H1() const; 
            double H2(const int nf = 5, const double Q = 0) const;
            virtual double CxFCxF(double,double,double,int);
            virtual double ME(std::vector<double>,std::vector<double>);
            virtual double MEIntegrated(double,std::vector<double>);

        private:
            // Factory variables
            static ProcessRegistrar registrar;

            double CAA_E[2],CAA_O[2],CZA_E[2],CZA_O[2],CZZ_E[2],CZZ_O[2];
    };

    class A0 : public Process {
        public:
            A0(const IO::Settings &, const std::pair<Beam,Beam>);
            static Process* create(const IO::Settings &s, const std::pair<Beam,Beam> b) {return new A0(s,b);}
//            virtual Process* Clone() const;
            virtual void InitPartons();
            virtual Partons GetPartons(int i = 0) const;
            virtual void SetInitState() {initState=InitialState::qq;}
            double H1() const; 
            double H2(const int nf = 5, const double Q = 0) const;
            virtual double CxFCxF(double,double,double,int);
            virtual double ME(std::vector<double>,std::vector<double>);
            virtual double MEIntegrated(double,std::vector<double>);

        private:
            // Factory variables
            static ProcessRegistrar registrar;

            double C_E[2],C_O[2];
    };

    class Z0 : public Process {
        public:
            Z0(IO::Settings &);
            static Process* create(IO::Settings &s) {return new Z0(s);}
//            virtual Process* Clone() const;
            virtual void InitPartons();
            virtual Partons GetPartons(int i = 0) const;
            virtual void SetInitState() {initState=InitialState::qq;}
            double H1() const; 
            double H2(const int nf = 5, const double Q = 0) const;
            virtual double CxFCxF(double,double,double,int);
            virtual double ME(std::vector<double>,std::vector<double>);
            virtual double MEIntegrated(double,std::vector<double>);

        private:
            // Factory variables
            static ProcessRegistrar registrar;

            double CAA_E[2],CAA_O[2],CZA_E[2],CZA_O[2],CZZ_E[2],CZZ_O[2];
    };

    class Wpm : public Process {
        public:
            Wpm(IO::Settings &);
            static Process* create(IO::Settings &s) {return new Wpm(s);}
//            virtual Process* Clone() const;
            virtual void InitPartons();
            virtual Partons GetPartons(int i = 0) const;
            virtual void SetInitState() {initState=InitialState::qq;}
            double H1() const; 
            double H2(const int nf = 5, const double Q = 0) const;
            virtual double CxFCxF(double,double,double,int);
            virtual double ME(std::vector<double>,std::vector<double>);
            virtual double MEIntegrated(double,std::vector<double>);

        private:
            // Factory variables
            static ProcessRegistrar registrar;

            double CAA_E[2],CAA_O[2],CZA_E[2],CZA_O[2],CZZ_E[2],CZZ_O[2];
    };

    class WPlus : public Wpm {
        public:
            WPlus(IO::Settings &);
            static Process* create(IO::Settings &s) {return new WPlus(s);}
//            virtual Process* Clone() const;
            virtual void InitPartons();
            virtual Partons GetPartons(int i = 0) const;
            virtual void SetInitState() {initState=InitialState::qq;}
            double H1() const; 
            double H2(const int nf = 5, const double Q = 0) const;
            virtual double CxFCxF(double,double,double,int);
            virtual double ME(std::vector<double>,std::vector<double>);
            virtual double MEIntegrated(double,std::vector<double>);

        private:
            // Factory variables
            static ProcessRegistrar registrar;

            double CAA_E[2],CAA_O[2],CZA_E[2],CZA_O[2],CZZ_E[2],CZZ_O[2];
    };

    class WMinus : public Wpm {
        public:
            WMinus(IO::Settings &);
            static Process* create(IO::Settings &s) {return new WMinus(s);}
//            virtual Process* Clone() const;
            virtual void InitPartons();
            virtual Partons GetPartons(int i = 0) const;
            virtual void SetInitState() {initState=InitialState::qq;}
            double H1() const; 
            double H2(const int nf = 5, const double Q = 0) const;
            virtual double CxFCxF(double,double,double,int);
            virtual double ME(std::vector<double>,std::vector<double>);
            virtual double MEIntegrated(double,std::vector<double>);

        private:
            // Factory variables
            static ProcessRegistrar registrar;

            double CAA_E[2],CAA_O[2],CZA_E[2],CZA_O[2],CZZ_E[2],CZZ_O[2];
    };

    class Higgs : public Process {
        public:
            Higgs(IO::Settings &);
            static Process* create(IO::Settings &s) {return new Higgs(s);}
//            virtual Process* Clone() const;
            virtual void InitPartons();
            virtual Partons GetPartons(int i = 0) const;
            virtual void SetInitState() {initState=InitialState::gg;}
            double H1() const; 
            double H2(const int nf = 5, const double Q = 0) const;
            virtual double CxFCxF(double,double,double,int);
            virtual double ME(std::vector<double>,std::vector<double>);
            virtual double MEIntegrated(double,std::vector<double>);

        private:
            // Factory variables
            static ProcessRegistrar registrar;

            double CAA_E[2],CAA_O[2],CZA_E[2],CZA_O[2],CZZ_E[2],CZZ_O[2];
    };

    class HiggsJet : public Process {
        public:
            HiggsJet(IO::Settings &);
            static Process* create(IO::Settings &s) {return new HiggsJet(s);}
//            virtual Process* Clone() const;
            virtual void InitPartons();
            virtual Partons GetPartons(int i = 0) const;
            virtual void SetInitState() {initState=InitialState::qq;}
            double H1() const; 
            double H2(const int nf = 5, const double Q = 0) const;
            virtual double CxFCxF(double,double,double,int);
            virtual double ME(std::vector<double>,std::vector<double>);
            virtual double MEIntegrated(double,std::vector<double>);

        private:
            // Factory variables
            static ProcessRegistrar registrar;

            double CAA_E[2],CAA_O[2],CZA_E[2],CZA_O[2],CZZ_E[2],CZZ_O[2];
    };

    class Diboson : public Process {
        public:
            Diboson(IO::Settings &);
            static Process* create(IO::Settings &s) {return new Diboson(s);}
//            virtual Process* Clone() const;
            virtual void InitPartons();
            virtual Partons GetPartons(int i = 0) const;
            virtual void SetInitState() {initState=InitialState::qq;}
            double H1() const; 
            double H2(const int nf = 5, const double Q = 0) const;
            virtual double CxFCxF(double,double,double,int);
            virtual double ME(std::vector<double>,std::vector<double>);
            virtual double MEIntegrated(double,std::vector<double>);

        private:
            // Factory variables
            static ProcessRegistrar registrar;

            double CAA_E[2],CAA_O[2],CZA_E[2],CZA_O[2],CZZ_E[2],CZZ_O[2];
    };

    class ZZ : public Diboson {
        public:
            ZZ(IO::Settings &);
            static Process* create(IO::Settings &s) {return new ZZ(s);}
//            virtual Process* Clone() const;
            virtual void InitPartons();
            virtual Partons GetPartons(int i = 0) const;
            virtual void SetInitState() {initState=InitialState::qq;}
            double H1() const; 
            double H2(const int nf = 5, const double Q = 0) const;
            virtual double CxFCxF(double,double,double,int);
            virtual double ME(std::vector<double>,std::vector<double>);
            virtual double MEIntegrated(double,std::vector<double>);

        private:
            // Factory variables
            static ProcessRegistrar registrar;

            double CAA_E[2],CAA_O[2],CZA_E[2],CZA_O[2],CZZ_E[2],CZZ_O[2];
    };

    class WW : public Diboson {
        public:
            WW(IO::Settings &);
            static Process* create(IO::Settings &s) {return new WW(s);}
//            virtual Process* Clone() const;
            virtual void InitPartons();
            virtual Partons GetPartons(int i = 0) const;
            virtual void SetInitState() {initState=InitialState::qq;}
            double H1() const; 
            double H2(const int nf = 5, const double Q = 0) const;
            virtual double CxFCxF(double,double,double,int);
            virtual double ME(std::vector<double>,std::vector<double>);
            virtual double MEIntegrated(double,std::vector<double>);

        private:
            // Factory variables
            static ProcessRegistrar registrar;

            double CAA_E[2],CAA_O[2],CZA_E[2],CZA_O[2],CZZ_E[2],CZZ_O[2];
    };

    class AA : public Diboson {
        public:
            AA(IO::Settings &);
            static Process* create(IO::Settings &s) {return new AA(s);}
//            virtual Process* Clone() const;
            virtual void InitPartons();
            virtual Partons GetPartons(int i = 0) const;
            virtual void SetInitState() {initState=InitialState::qq;}
            double H1() const; 
            double H2(const int nf = 5, const double Q = 0) const;
            virtual double CxFCxF(double,double,double,int);
            virtual double ME(std::vector<double>,std::vector<double>);
            virtual double MEIntegrated(double,std::vector<double>);

        private:
            // Factory variables
            static ProcessRegistrar registrar;

            double CAA_E[2],CAA_O[2],CZA_E[2],CZA_O[2],CZZ_E[2],CZZ_O[2];
    };

    class HiggsAssociated : public Process {
        public:
            HiggsAssociated(IO::Settings &);
            static Process* create(IO::Settings &s) {return new HiggsAssociated(s);}
//            virtual Process* Clone() const;
            virtual void InitPartons();
            virtual Partons GetPartons(int i = 0) const;
            virtual void SetInitState() {initState=InitialState::qq;}
            double H1() const; 
            double H2(const int nf = 5, const double Q = 0) const;
            virtual double CxFCxF(double,double,double,int);
            virtual double ME(std::vector<double>,std::vector<double>);
            virtual double MEIntegrated(double,std::vector<double>);

        private:
            // Factory variables
            static ProcessRegistrar registrar;

            double CAA_E[2],CAA_O[2],CZA_E[2],CZA_O[2],CZZ_E[2],CZZ_O[2];
    };

    class HiggsW : public HiggsAssociated {
        public:
            HiggsW(IO::Settings &);
            static Process* create(IO::Settings &s) {return new HiggsW(s);}
//            virtual Process* Clone() const;
            virtual void InitPartons();
            virtual Partons GetPartons(int i = 0) const;
            virtual void SetInitState() {initState=InitialState::qq;}
            double H1() const; 
            double H2(const int nf = 5, const double Q = 0) const;
            virtual double CxFCxF(double,double,double,int);
            virtual double ME(std::vector<double>,std::vector<double>);
            virtual double MEIntegrated(double,std::vector<double>);

        private:
            // Factory variables
            static ProcessRegistrar registrar;

            double CAA_E[2],CAA_O[2],CZA_E[2],CZA_O[2],CZZ_E[2],CZZ_O[2];
    };

    class HiggsZ : public HiggsAssociated {
        public:
            HiggsZ(IO::Settings &);
            static Process* create(IO::Settings &s) {return new HiggsZ(s);}
//            virtual Process* Clone() const;
            virtual void InitPartons();
            virtual Partons GetPartons(int i = 0) const;
            virtual void SetInitState() {initState=InitialState::qq;}
            double H1() const; 
            double H2(const int nf = 5, const double Q = 0) const;
            virtual double CxFCxF(double,double,double,int);
            virtual double ME(std::vector<double>,std::vector<double>);
            virtual double MEIntegrated(double,std::vector<double>);

        private:
            // Factory variables
            static ProcessRegistrar registrar;

            double CAA_E[2],CAA_O[2],CZA_E[2],CZA_O[2],CZZ_E[2],CZZ_O[2];
    };

    class HiggsBbar : public Process {
        public:
            HiggsBbar(IO::Settings &);
            static Process* create(IO::Settings &s) {return new HiggsBbar(s);}
//            virtual Process* Clone() const;
            virtual void InitPartons();
            virtual Partons GetPartons(int i = 0) const;
            virtual void SetInitState() {initState=InitialState::qq;}
            double H1() const; 
            double H2(const int nf = 5, const double Q = 0) const;
            virtual double CxFCxF(double,double,double,int);
            virtual double ME(std::vector<double>,std::vector<double>);
            virtual double MEIntegrated(double,std::vector<double>);

        private:
            // Factory variables
            static ProcessRegistrar registrar;

            double CAA_E[2],CAA_O[2],CZA_E[2],CZA_O[2],CZZ_E[2],CZZ_O[2];
    };

}

#endif
