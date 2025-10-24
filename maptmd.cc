#include <stdio.h>
#include <cmath>

const double hat_z = 0.5;
const double hat_x = 0.1;

double g1(double x) {
    const double N1      = 0.35;
    const double sigma1  = -0.26;
    const double alpha1  = 0.18;

    const double alphasq1 = alpha1 * alpha1;
    return N1 * std::pow(x, sigma1) * std::pow(1.0 - x, alphasq1)
         / (std::pow(hat_x, sigma1) * std::pow(1.0 - hat_x, alphasq1));
}

double g2(double x) {
    const double N2      = 0.019;
    const double sigma2  = 10.17;
    const double alpha2  = 5.42;

    const double alphasq2 = alpha2 * alpha2;
    return N2 * std::pow(x, sigma2) * std::pow(1.0 - x, alphasq2)
         / (std::pow(hat_x, sigma2) * std::pow(1.0 - hat_x, alphasq2));
}

double g3(double x) {
    const double N3      = 0.000355;
    const double sigma3  = 10.17;
    const double alpha3  = 2.14;

    const double alphasq3 = alpha3 * alpha3;
    return N3 * std::pow(x, sigma3) * std::pow(1.0 - x, alphasq3)
         / (std::pow(hat_x, sigma3) * std::pow(1.0 - hat_x, alphasq3));
}

double g4(double z) {
    const double N4       = 0.00082; // pion, GeV^2
    const double beta1    = 5.19;
    const double delta1   = 0.017;
    const double gamma1   = 1.46;

    const double deltasq1 = delta1 * delta1;
    const double gammasq1 = gamma1 * gamma1;
    return N4 * (std::pow(z, beta1) + deltasq1) * std::pow(1.0 - z, gammasq1)
         / ((std::pow(hat_z, beta1) + deltasq1) * std::pow(1.0 - hat_z, gammasq1));
}

double g5(double z) {
    const double N5       = 0.095;
    const double beta2    = 2.3;
    const double delta2   = 0.19;
    const double gamma2   = 0.8;

    const double deltasq2 = delta2 * delta2;
    const double gammasq2 = gamma2 * gamma2;
    return N5 * (std::pow(z, beta2) + deltasq2) * std::pow(1.0 - z, gammasq2)
         / ((std::pow(hat_z, beta2) + deltasq2) * std::pow(1.0 - hat_z, gammasq2));
}

double gK(double bTsq) {
    const double g2 = 0.12;
    return -g2 * g2 * (bTsq / 2.0);
}

// main
double f1_NP(double x, double bTsq, double zeta, double Q0) {
    const double lambda  = 0.49;
    const double lambda2 = 0.081;

    const double lambdasq  = lambda  * lambda;
    const double lambda2sq = lambda2 * lambda2;

    double g1v = g1(x);
    double g2v = g2(x);
    double g3v = g3(x);

    double term1 = g1v * exp(-g1v * bTsq / 4.0);
    double term2 = lambdasq * g2v * g2v * (1.0 - g2v * bTsq / 4.0) * exp(-g2v * bTsq / 4.0);
    double term3 = lambda2sq * g3v * exp(-g3v * bTsq / 4.0);

    double denom = g1v + lambdasq * g2v * g2v + lambda2sq * g3v;
    double ratio = (term1 + term2 + term3) / denom;
    double expo  = pow(zeta / (Q0 * Q0), gK(bTsq) / 2.0);

    return ratio * expo;
}

int main(int argc, char *argv[]) {
    if (argc != 4) {
        fprintf(stderr, "Usage: %s <bT> <zeta> <Q0>\n", argv[0]);
        return 1;
    }
    double bT   = atof(argv[1]);
    double zeta = atof(argv[2]);
    double Q0   = atof(argv[3]);
    
    double bTsq  = bT * bT;

    const int    Nsteps = 100;
    const double dx     = 1.0 / Nsteps;
    printf("x,g1,g2,g3,gK,f1_NP\n");

    for(int i = 1; i < Nsteps; ++i) {
        double x   = i * dx;
        double g1v = g1(x);
        double g2v = g2(x);
        double g3v = g3(x);
        double gKv = gK(bTsq);
        double f1  = f1_NP(x, bTsq, zeta, Q0);

        printf("%.4f,%.6f,%.6f,%.6f,%.6f,%.6f\n",
               x, g1v, g2v, g3v, gKv, f1);
    }

    return 0;
}

