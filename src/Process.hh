#ifndef PROCESS_HH
#define PROCESS_HH

#include <vector>
#include <unordered_map>

#include "Enums.hh"

class Electroweak;

namespace IO {
    class Settings;
}

namespace Process {
    typedef std::vector<std::pair<int,int>> Partons;

    class Process {
        public:
            // General setup for the process class
            Process() {}
            virtual Process* Clone() const = 0;
            void Initialize(IO::Settings &s);

            // Information about the calculation
            double ECM() {return ecm;}
            Beam GetBeam() {return beam;}
            Electroweak* GetEW() {return ew;}
            virtual Partons GetPartons(int i = 0) = 0;
            virtual int GetChannels();
            InitialState GetInitState() {return initState;}

            // Information containing to the hard part and matrix element
            virtual double H(const int, const double);
            virtual double H1() {return 0;} 
            virtual double H2(const double Q = 0) {return 0;} 
            virtual double ME(std::vector<double>,std::vector<double>) {return 0;}
            virtual double GetCoupling(const double) {return 0.5;}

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

    class DrellYan : protected Process {
        public:
            DrellYan(IO::Settings &s);
            static Process* create(IO::Settings &s) {return new DrellYan(s);}
            virtual Process* Clone() const;
            virtual Partons GetPartons(int i = 0);
            virtual void SetInitState() {initState=InitialState::qq;}

            // Factory variables
            static Registrar registrar;

        private:
            double CAA_E[2],CAA_O[2],CZA_E[2],CZA_O[2],CZZ_E[2],CZZ_O[2];
    };

}

#endif
