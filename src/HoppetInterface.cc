#include <functional>
#include "../include/hoppet_v1.h"
#include "HoppetInterface.hh"
#include "Process.hh"

void HoppetStart(Process *p) {
    double dy = 0.1;
    int nloop = 3;
    hoppetStart(dy,nloop);
    hoppetSetPoleMassVFN(p -> GetMC(), p -> GetMB(), p -> GetMT());
    std::function<void(const double&, const double&, double*)> pdf;
    pdf = std::function<void(const double&, const double&, double*)>(std::bind(&PDF::AXpdfVec,p->pdf,std::placeholders::_1,std::placeholders::_2,std::placeholders::_3));
    hoppetAssign(pdf); 
}
