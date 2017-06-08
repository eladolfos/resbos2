#ifndef PROCESSFACTORY_HH
#define PROCESSFACTORY_HH

namespace Process {

    typedef Process* (*CreateProcessFn) (void);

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
