#include "Process.hh"

using namespace Process;

Registrar DrellYan::registrar("DrellYan",DrellYan::create);
Registrar Wp::registrar("Wp",Wp::create);
Registrar Wm::registrar("Wp",Wm::create);
