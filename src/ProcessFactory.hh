#ifndef PROCESSFACTORY_HH
#define PROCESSFACTORY_HH

typedef Process* (*CreateProcessFn) (void);

namespace Process {

    class ProcessFactory {
        private:
            ProcessFactory();
            ProcessFactory(const ProcessFactory &) { }
            ProcessFactory &operator = (const ProcessFactory &) { return *this; }

            typedef std::map<std::string, CreateProcessFn> ProcessMap;
            ProcessMap m_ProcessMap;

        public:
            ~ProcessFactory() { m_ProcessMap.clear(); }

            static ProcessFactory *Get() {
                static ProcessFactory instance;
                return &instance;
            }

            void Register(const std::string &ProcessName, CreateProcessFn pfnCreate);
            Process *CreateProcess(const std::string &ProcessName);
    };

}

#endif
