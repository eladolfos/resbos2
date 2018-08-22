#ifndef FFTW_HH
#define FFTW_HH

#include <complex>
#include <vector>

#include "fftw3.h"

class FFT { 
    public:
        FFT(const int& size) {};
        virtual ~FFT() {};

        virtual std::vector<double> Convolve(const std::vector<double>&, const std::vector<double>&) = 0;
};

class FFTW : public FFT {
    public:
        FFTW(const int& size);
        ~FFTW();

        std::vector<double> Convolve(const std::vector<double>&,const std::vector<double>&);

    private:
        std::complex<double> zeta(const double&, const double&);

        int _size;
        double _stepSize;
        std::complex<double> *f, *g, *u, *v;
        fftw_plan pBackward1, pBackward2, pBackward3, pBackward4;
        fftw_plan pForward1, pForward2;
};

#endif
