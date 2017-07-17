#include "Process.hh"
#include "ProcessFactory.hh"

namespace Process {

    // List off all the processes available, need to find a way for user to easily extend
    ProcessFactory::ProcessFactory(){
        Register("ZU", &ZU::Create);
        Register("ZD", &ZD::Create);
        Register("DYTot", &DYTot::Create);
        Register("H0", &H0::Create);
    }

    // Store all possible processes in a map to find later
    void ProcessFactory::Register(const std::string &ProcessName, CreateProcessFn pfnCreate)
    {
        m_ProcessMap[ProcessName] = pfnCreate;
    }

    // Function to create the correct process based of the input
    Process *ProcessFactory::CreateProcess(const std::string &ProcessName)
    {
        ProcessMap::iterator it = m_ProcessMap.find(ProcessName);
        if(it!=m_ProcessMap.end()) return it->second();
        else return NULL;
    }

}
