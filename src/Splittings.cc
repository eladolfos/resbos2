#include "Process.hh"
#include "HoppetInterface.hh"

double Process::P1ConvF(int pid, double x, double muF) {
    std::map<int, double> results = GetConvolution(muF, x, 0, 0, 1);
    return results[pid];
}

double Process::P2ConvF(int pid, double x, double muF) {
    std::map<int, double> results = GetConvolution(muF, x, 0, 0, 2);
    return results[pid];
}

double Process::P3ConvF(int pid, double x, double muF) {
    std::map<int, double> results = GetConvolution(muF, x, 0, 0, 3);
    return results[pid];
}

double Process::P1P1ConvF(int pid, double x, double muF) {
    std::map<int, double> results = GetConvolution(muF, x, 0, 1, 1);
    return results[pid];
}

double Process::P1P2ConvF(int pid, double x, double muF) {
    std::map<int, double> results = GetConvolution(muF, x, 0, 1, 2);
    return results[pid];
}

double Process::P2P1ConvF(int pid, double x, double muF) {
    std::map<int, double> results = GetConvolution(muF, x, 0, 2, 1);
    return results[pid];
}

double Process::P1P1P1ConvF(int pid, double x, double muF) {
    std::map<int, double> results = GetConvolution(muF, x, 1, 1, 1);
    return results[pid];
}

