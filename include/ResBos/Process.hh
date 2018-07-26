#ifndef PROCESS_HH
#define PROCESS_HH

#include <vector>
#include <unordered_map>
#include <map>
#include <memory>

#include "ResBos/Enums.hh"

class Electroweak;
class PhaseSpace;

namespace IO {
    class Settings;
}

namespace ResBos {
    class ResBos;

}

namespace Process {
    typedef std::vector<std::pair<int,int>> Partons;

    class Process {
        public:
            // General setup for the process class
            Process() {
                ps = NULL;
                ew = NULL;
            }
            virtual ~Process();
            
//            virtual Process* Clone() const = 0;
            void Initialize(ResBos::ResBos*, const IO::Settings&);
            virtual bool IsRegistered() = 0;

            // Information about the calculation
            virtual Electroweak* GetEW() const {return ew;}
            virtual PhaseSpace* GetPS() const {return ps;}
            virtual Partons GetPartons(int i = 0) const = 0;
            virtual int GetChannels() const = 0;
            virtual InitialState GetInitState() const = 0;

            // Information pertaining to the hard part and matrix element
            virtual int GetNDim() const = 0;
            virtual double H1() const = 0;
            virtual double H2(const int nf = 5, const double Q = 0) const = 0;
            virtual double ME(std::vector<double>,std::vector<double>) const = 0;
            virtual double GetCoupling(const double) const = 0;
            virtual double CxFCxF(double,double,double,int) const = 0;

            // Selector for different process types
            typedef std::unordered_map<std::string,void*> registryMap;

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
            ResBos::ResBos *resbos;
            PhaseSpace* ps;
            Partons partons;
            Electroweak *ew;
    };

    class ProcessFactory {
        public: 
            using TCreateMethod = std::unique_ptr<Process>(*)();
            TCreateMethod CreateFunc;

            ProcessFactory() = delete;
            static bool Register(const std::string, TCreateMethod);
            static std::unique_ptr<Process> Create(const std::string&);

        private:
            static std::map<std::string, TCreateMethod> methods;
    };

#define REGISTER(process) \
    bool process::registered = ProcessFactory::Register(process::GetName(), \
            process::Create);

}

#endif
