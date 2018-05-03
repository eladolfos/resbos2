#include <exception>
#include <stdexcpet>

#include "ResBos/Beam.hh"
#include "ResBos/Settings.hh"

namespace ResBos {

Beam::Beam() : energy{0}, beamType{BeamType::p} {}

Beam::Beam(int beamNum, IO::Settings settings) {

}

Beam::~Beam() {
    delete pdf;
    delete hoppet;
    delete convolution;
}

typedef ConvValues cv;
ConvMap Beam::CalcMap(int order, int pid, double x, double Q) const {
    ConvMap convMap;
    // Needed at alpha_s for Asymptotic and leading for DeltaSigma
    convMap[cv::F] = BeamPDF(pid,x,Q);
    convMap[cv::P1F] = BeamHoppet(pid,x,Q,1);

    // Needed at alpha_s^2 for Asymptotic and alpha_s for DeltaSigma
    if(order > 0) {
        convMap[cv::P2F] = BeamHoppet(pid,x,Q,2);
        convMap[cv::P1P1F] = BeamHoppet(pid,x,Q,1,1);
        convMap[cv::C1F] = BeamConvolution(pid,x,Q,Conv::C1);
        convMap[cv::C1P1F] = BeamConvolution(pid,x,Q,Conv::C1P1);

        // Gluon Inital states only
        if(pid == 0) {
            convMap[cv::G1Fi] = BeamConvolution(pid,x,Q,Conv::G1);
        }

        // Needed at alpha_s^3 for Asymptotic and alpha_s^2 for DeltaSigma
        if(order > 1) {
            convMap[cv::P3F] = BeamHoppet(pid,x,Q,3);
            convMap[cv::P1P2F] = BeamHoppet(pid,x,Q,1,2);
            convMap[cv::P2P1F] = BeamHoppet(pid,x,Q,2,1);
            convMap[cv::P1P1P1F] = BeamHoppet(pid,x,Q,1,1,1);
            convMap[cv::C1P2F] = BeamConvolution(pid,x,Q,Conv::C1P2);
            convMap[cv::C1P1P1F] = BeamConvolution(pid,x,Q,Conv::C1P1P1);
            convMap[cv::C2F] = BeamConvolution(pid,x,Q,Conv::C2);
            convMap[cv::C2P1F] = BeamConvolution(pid,x,Q,Conv::C2P1);

            // Gluon Initial states only
            if(pid == 0) {
                convMap[cv::G1P1Fi] = BeamConvolution(pid,x,Q,Conv::G1P1);
            }
        }
    }

    return convMap;
}

double BeamPDF(int pid, double x, double Q) const {
    if(beamType == BeamType::p) 
        return pdf -> Apdf(pid,x,Q);
    else if(beamType == BeamType::pb) 
        return pdf -> Apdf(-pid,x,Q);
    else if(beamType == BeamType::n) {
        if(abs(pid) == 1) pid = signbit(pid)*2;
        else if(abs(pid) == 2) pid = signbit(pid)*1;
        return pdf -> Apdf(pid,x,Q);
    } else if(beamType == BeamType::Cu) {
        int pid2 = pid;
        if(abs(pid) == 1) pid2 = signbit(pid)*2;
        else if(abs(pid) == 2) pid2 = signbit(pid)*1;
        return 0.4*pdf -> Apdf(pid,x,Q) + 0.6*pdf -> Apdf(pid2,x,Q);
    } else {
        throw std::runtime_error("Beam: Invalid beam type");
    }
}

double BeamHoppet(int pid, double x, double Q, int i, int j, int k) const {
    if(beamType == BeamType::p) 
        return hoppet -> GetConvolution(pid,x,Q,i,j,k);
    else if(beamType == BeamType::pb) 
        return hoppet -> GetConvolution(-pid,x,Q,i,j,k);
    else if(beamType == BeamType::n) {
        if(abs(pid) == 1) pid = signbit(pid)*2;
        else if(abs(pid) == 2) pid = signbit(pid)*1;
        return hoppet -> GetConvolution(pid,x,Q,i,j,k);
    } else if(beamType == BeamType::Cu) {
        int pid2 = pid;
        if(abs(pid) == 1) pid2 = signbit(pid)*2;
        else if(abs(pid) == 2) pid2 = signbit(pid)*1;
        return 0.4*hoppet -> GetConvolution(pid,x,Q,i,j,k) 
             + 0.6*hoppet -> GetConvolution(pid2,x,Q,i,j,k);
    } else {
        throw std::runtime_error("Beam: Invalid beam type");
    }
}

double BeamConvolution(int pid, double x, double Q, Conv conv) const {
    if(beamType == BeamType::p) 
        return convolution -> GetConvolution(pid,x,Q,conv);
    else if(beamType == BeamType::pb) 
        return convolution -> GetConvolution(-pid,x,Q,conv);
    else if(beamType == BeamType::n) {
        if(abs(pid) == 1) pid = signbit(pid)*2;
        else if(abs(pid) == 2) pid = signbit(pid)*1;
        return convolution -> GetConvolution(pid,x,Q,conv);
    } else if(beamType == BeamType::Cu) {
        int pid2 = pid;
        if(abs(pid) == 1) pid2 = signbit(pid)*2;
        else if(abs(pid) == 2) pid2 = signbit(pid)*1;
        return 0.4*convolution -> GetConvolution(pid,x,Q,conv) 
             + 0.6*convolution -> GetConvolution(pid2,x,Q,conv);
    } else {
        throw std::runtime_error("Beam: Invalid beam type");
    }
}

}
