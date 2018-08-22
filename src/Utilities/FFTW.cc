#include "ResBos/FFTW.hh"

FFTW::FFTW(const int& size) : _size(size), FFT(size) {
    pBackward1 = fftw_plan_dft_1d(_size, reinterpret_cast<fftw_complex*>(f),
            reinterpret_cast<fftw_complex*>(u), FFTW_BACKWARD, FFTW_MEASURE);
    pBackward2 = fftw_plan_dft_1d(_size, reinterpret_cast<fftw_complex*>(g),
            reinterpret_cast<fftw_complex*>(v), FFTW_BACKWARD, FFTW_MEASURE);
    pBackward3 = fftw_plan_dft_1d(_size, reinterpret_cast<fftw_complex*>(f), 
            reinterpret_cast<fftw_complex*>(v), FFTW_BACKWARD, FFTW_MEASURE);
    pBackward4 = fftw_plan_dft_1d(_size, reinterpret_cast<fftw_complex*>(g), 
            reinterpret_cast<fftw_complex*>(f), FFTW_BACKWARD, FFTW_MEASURE);

    pForward1 = fftw_plan_dft_1d(_size, reinterpret_cast<fftw_complex*>(u), 
            reinterpret_cast<fftw_complex*>(f), FFTW_FORWARD, FFTW_MEASURE);
    pForward2 = fftw_plan_dft_1d(_size, reinterpret_cast<fftw_complex*>(v), 
            reinterpret_cast<fftw_complex*>(u), FFTW_FORWARD, FFTW_MEASURE);
}

FFTW::~FFTW() {
    fftw_destroy_plan(pBackward1);
    fftw_destroy_plan(pBackward2);
    fftw_destroy_plan(pBackward3);
    fftw_destroy_plan(pBackward4);
    fftw_destroy_plan(pForward1);
    fftw_destroy_plan(pForward2);
    fftw_free(f);
    fftw_free(g);
    fftw_free(u);
    fftw_free(v);
}

std::complex<double> FFTW::zeta(const double& k, const double& N) {
    return exp(2.0*std::complex<double>(0,1)*M_PI*k/N);
}

std::vector<double> FFTW::Convolve(const std::vector<double>& func1,
                                   const std::vector<double>& func2) {

    // Initialize arrays
    for(int i = 0; i < _size; ++i) {
        f[i] = func1[i];
        g[i] = func2[i];
    }

    // Preform first convolution
    fftw_execute(pBackward1);
    fftw_execute(pBackward2);

    for(int i = 0; i < _size; ++i) {
        u[i] = u[i]*v[i];
    }

    // Shift values to dealiase the convolution
    for(int i = 0; i < _size; ++i) {
        f[i] = f[i]*zeta(i,2*_size);
        g[i] = g[i]*zeta(i,2*_size);
    }

    fftw_execute(pBackward3);
    fftw_execute(pBackward4);

    for(int i = 0; i < _size; ++i) {
        v[i] = v[i]*f[i];
    }

    // Convert back to starting space
    fftw_execute(pForward1);
    fftw_execute(pForward2);

    // Combine two convolutions to obtain correct linear convolution
    std::vector<double> result;
    for(int i = 0; i < _size; ++i) {
        f[i] += zeta(-i,2*_size)*u[i];
        result.push_back(f[i].real()/(2*_size)*_stepSize);
    }

    return result;
}
