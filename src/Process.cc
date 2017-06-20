#include "Process.hh"
#include "QCDConst.hh"
#include "Pdf.hh"
#include "HoppetInterface.hh"
#include "Convolution.hh"

namespace Process {
    using namespace QCD;

    double Process::GetYMax(double Q, double qt) {
        double t1 = ecm*ecm;
        double t2 = sqrt(qt*qt+Q*Q);
        double t3 = 2*ecm*t2;

        return acosh(t1/t3);
    }

    double Process::GetConvolution(int pid, double x, double Q, Conv c) {
        return conv -> GetConv(pid,x,Q,c);
    }

    typedef ConvValues cv;
    ConvMap Process::CalcMap(int pid1, int pid2, double x1, double x2, double Q) {
        ConvMap convMap;
        convMap[cv::Fi] = pdf -> Apdf(pid1,x1,Q);
        convMap[cv::Fj] = pdf -> Apdf(pid2,x2,Q);
        convMap[cv::P1Fi] = hoppet -> GetConvolution(pid1,x1,Q,1);
        convMap[cv::P1Fj] = hoppet -> GetConvolution(pid2,x2,Q,1);
        convMap[cv::P2Fi] = hoppet -> GetConvolution(pid1,x1,Q,2);
        convMap[cv::P2Fj] = hoppet -> GetConvolution(pid2,x2,Q,2);
        convMap[cv::P3Fi] = hoppet -> GetConvolution(pid1,x1,Q,3);
        convMap[cv::P3Fj] = hoppet -> GetConvolution(pid2,x2,Q,3);
        convMap[cv::P1P1Fi] = hoppet -> GetConvolution(pid1,x1,Q,1,1);
        convMap[cv::P1P1Fj] = hoppet -> GetConvolution(pid2,x2,Q,1,1);
        convMap[cv::P1P1P1Fi] = hoppet -> GetConvolution(pid1,x1,Q,1,1,1);
        convMap[cv::P1P1P1Fj] = hoppet -> GetConvolution(pid2,x2,Q,1,1,1);
        convMap[cv::C1Fi] = GetConvolution(pid1,x1,Q,Conv::C1);
        convMap[cv::C1Fj] = GetConvolution(pid2,x2,Q,Conv::C1);
        convMap[cv::C1P1Fi] = GetConvolution(pid1,x1,Q,Conv::C1P1);
        convMap[cv::C1P1Fj] = GetConvolution(pid2,x2,Q,Conv::C1P1);
        convMap[cv::C1P2Fi] = GetConvolution(pid1,x1,Q,Conv::C1P2);
        convMap[cv::C1P2Fj] = GetConvolution(pid2,x2,Q,Conv::C1P2);
        convMap[cv::C1P1P1Fi] = GetConvolution(pid1,x1,Q,Conv::C1P1P1);
        convMap[cv::C1P1P1Fj] = GetConvolution(pid2,x2,Q,Conv::C1P1P1);
        convMap[cv::C2Fi] = GetConvolution(pid1,x1,Q,Conv::C2);
        convMap[cv::C2Fj] = GetConvolution(pid2,x2,Q,Conv::C2);
        convMap[cv::C2P1Fi] = GetConvolution(pid1,x1,Q,Conv::C2P1);
        convMap[cv::C2P1Fj] = GetConvolution(pid2,x2,Q,Conv::C2P1);
    }


    double ZU::H1() { 
        return CF*(pi2/2.0-4); 
    }

    double ZU::H2(const int nf) {
        return CF*CA*(59*ZETA3/18.0-1535/192.0+215*pi2/216.0-pow(pi2,2)/240.0)+0.25*CF*CF*(-15*ZETA3+511.0/16.0-67*pi2/12.0+17*pow(pi2,2)/45.0)
            +CF*nf/864.0*(192*ZETA3+1143-152*pi2);
    }

    Partons ZU::GetIncoming() {
        Partons partons;
        partons.push_back(std::make_pair(2,-2));
        partons.push_back(std::make_pair(4,-4));
        return partons;
    }

    double ZD::H1() { 
        return CF*(pi2/2.0-4); 
    }

    double ZD::H2(const int nf) {
        return CF*CA*(59*ZETA3/18.0-1535/192.0+215*pi2/216.0-pow(pi2,2)/240.0)+0.25*CF*CF*(-15*ZETA3+511.0/16.0-67*pi2/12.0+17*pow(pi2,2)/45.0)
            +CF*nf/864.0*(192*ZETA3+1143-152*pi2);
    }

    Partons ZD::GetIncoming() {
        Partons partons;
        partons.push_back(std::make_pair(1,-1));
        partons.push_back(std::make_pair(3,-3));
        partons.push_back(std::make_pair(5,-5));
        return partons;
    }

    double DYTot::H1() { 
        return CF*(pi2/2.0-4); 
    }

    double DYTot::H2(const int nf) {
        return CF*CA*(59*ZETA3/18.0-1535/192.0+215*pi2/216.0-pow(pi2,2)/240.0)+0.25*CF*CF*(-15*ZETA3+511.0/16.0-67*pi2/12.0+17*pow(pi2,2)/45.0)
            +CF*nf/864.0*(192*ZETA3+1143-152*pi2);
    }
    Partons DYTot::GetIncoming() {
        Partons partons;
        partons.push_back(std::make_pair(2,-2));
        partons.push_back(std::make_pair(4,-4));
        partons.push_back(std::make_pair(1,-1));
        partons.push_back(std::make_pair(3,-3));
        partons.push_back(std::make_pair(5,-5));
        return partons;
    }

}
