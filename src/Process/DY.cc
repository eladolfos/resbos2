#include "../Process.hh"

double DY::CAA[2], DY::CZZ[2], DY::CZA[2];
std::vector<double> DY::angle(4), DY::CM(3);

double DY::METest() {
    return H(91.18);
}

double DY::H(const double mu) {
    int nf = pdf -> NFL(mu);
    if(HOrder==0) return 1;
    else if(HOrder==1) return 1+pdf->Alpi(mu)*H1();
    else if(HOrder==2) return 1+pdf->Alpi(mu)*(H1()+pdf->Alpi(mu)*H2(nf));
    else throw std::runtime_error("Invalid HOrder value");
}

constexpr double DY::H1() {
    return 4.0/3.0*(M_PI*M_PI/2-4);
}

constexpr double DY::H2(const int nf) {
    return CF*CA*(59*ZETA3/18.0-1535/192.0+215*M_PI*M_PI/216-pow(M_PI,4)/240)+0.25*CF*CF*(-15*ZETA3+511/16.0-67*M_PI*M_PI/12+17*pow(M_PI,4)/45.0)
        +CF*nf/864.0*(192*ZETA3+1143-152-152*M_PI*M_PI);
}
