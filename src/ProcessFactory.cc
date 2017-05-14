#include "Process.hh"
#include "ProcessFactory.hh"

ProcessFactory::ProcessFactory(){
  Register("WP", &Wp::Create);
  Register("WM", &Wm::Create);
  Register("ZU", &ZU::Create);
  Register("ZD", &ZD::Create);
  Register("Z0", &Z0::Create);
  Register("A0", &A0::Create);
  Register("H0", &H0::Create);
  Register("HJ", &HJ::Create);
  Register("AA", &AA::Create);
  Register("AG", &AG::Create);
  Register("ZZ", &ZZ::Create);
  Register("ZG", &ZG::Create);
  Register("WW", &WW::Create);
  Register("Wtb", &Wtb::Create);
  Register("ATLAS", &ATLAS::Create);
}

void ProcessFactory::Register(const std::string &ProcessName, CreateProcessFn pfnCreate)
{
  m_ProcessMap[ProcessName] = pfnCreate;
}

Process *ProcessFactory::CreateProcess(const std::string &ProcessName)
{
  ProcessMap::iterator it = m_ProcessMap.find(ProcessName);
  if(it!=m_ProcessMap.end()) return it->second();
  else return NULL;
}
