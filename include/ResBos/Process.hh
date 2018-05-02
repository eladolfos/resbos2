#ifndef PROCESS_HH
#define PROCESS_HH

#include <vector>
#include <unordered_map>

#include "ResBos/Enums.hh"

class Electroweak;
class PhaseSpace;

namespace IO {
    class Settings;
}

namespace Process {
    typedef std::vector<std::pair<int,int>> Partons;

    class Process {
        public:
            // General setup for the process class
            Process() {}
//            virtual Process* Clone() const = 0;
            void Initialize(IO::Settings&);

            // Information about the calculation
            double ECM() {return ecm;}
            Beam GetBeam() {return beam;}
            Electroweak* GetEW() {return ew;}
            PhaseSpace* GetPS() {return ps;}
            virtual Partons GetPartons(int i = 0) = 0;
            int GetChannels() {return nChannels;}
            InitialState GetInitState() {return initState;}

            // Information containing to the hard part and matrix element
            virtual int GetNDim() const {return nDim;}
            virtual double H1() const {return 0;} 
            virtual double H2(const int nf = 5, const double Q = 0) const {return 0;}
            virtual double ME(std::vector<double>,std::vector<double>) = 0;
            virtual double MEIntegrated(double,std::vector<double>) = 0;
            virtual double GetCoupling(const double) {return 0.5;}

            // Set information about the calculation
            void SetECM(const double& ecm_) {ecm = ecm_;}
            void SetBeam(const Beam& beam_) {beam = beam_;}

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

        private:
            double ecm;
            Beam beam;
            Electroweak *ew;

    };

    struct Registrar {
        template<typename F>
        Registrar(std::string name, F func) {
            Process::registry()[name] = reinterpret_cast<void*>(func);
        }
    };

    class DrellYan : public Process {
        public:
            DrellYan(IO::Settings &);
            static Process* create(IO::Settings &s) {return new DrellYan(s);}
//            virtual Process* Clone() const;
            virtual Partons GetPartons(int i = 0);
            virtual void SetInitState() {initState=InitialState::qq;}
            double H1() const; 
            double H2(const int nf = 5, const double Q = 0) const;
            virtual double ME(std::vector<double>,std::vector<double>);
            virtual double MEIntegrated(double,std::vector<double>);

        private:
            // Factory variables
            static Registrar registrar;

            double CAA_E[2],CAA_O[2],CZA_E[2],CZA_O[2],CZZ_E[2],CZZ_O[2];
    };

}

#endif
