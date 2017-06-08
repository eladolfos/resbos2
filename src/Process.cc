#include "Process.hh"
#include "QCDConst.hh"

namespace Process {
    using namespace QCD;

    double ZU::H1() { 
        return CF*(pi2/2.0-4); 
    }

    double ZU::H2(const int nf) {
        return CF*CA*(59*ZETA3/18.0-1535/192.0+215*pi2/216.0-pow(pi2,2)/240.0)+0.25*CF*CF*(-15*ZETA3+511.0/16.0-67*pi2/12.0+17*pow(pi2,2)/45.0)
            +CF*nf/864.0*(192*ZETA3+1143-152*pi2);
    }

    double ZD::H1() { 
        return CF*(pi2/2.0-4); 
    }

    double ZD::H2(const int nf) {
        return CF*CA*(59*ZETA3/18.0-1535/192.0+215*pi2/216.0-pow(pi2,2)/240.0)+0.25*CF*CF*(-15*ZETA3+511.0/16.0-67*pi2/12.0+17*pow(pi2,2)/45.0)
            +CF*nf/864.0*(192*ZETA3+1143-152*pi2);
    }

    double DYTot::H1() { 
        return CF*(pi2/2.0-4); 
    }

    double DYTot::H2(const int nf) {
        return CF*CA*(59*ZETA3/18.0-1535/192.0+215*pi2/216.0-pow(pi2,2)/240.0)+0.25*CF*CF*(-15*ZETA3+511.0/16.0-67*pi2/12.0+17*pow(pi2,2)/45.0)
            +CF*nf/864.0*(192*ZETA3+1143-152*pi2);
    }

}
