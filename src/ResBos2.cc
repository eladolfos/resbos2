#include "ResBos2.hh"
#include "Process.hh"
#include "PhaseSpace.hh"
#include "Pdf.hh"
#include "HoppetInterface.hh"
#include "Convolution.hh"

namespace ResBos {
    ResBos::ResBos() {}

    ResBos::ResBos(const IO::Settings &s, Process::Process *p) : process(p) {
        
    }

    double ResBos::GetYMax(double Q, double qt) {
        double t1 = pow(process->ECM(),2);
        double t2 = sqrt(qt*qt+Q*Q);
        double t3 = 2*process->ECM()*t2;

        return acosh(t1/t3);
    }

    std::function<double(double*,double)> ResBos::GetXSect() {
        auto func = [this](double *x, double wgt) {return XSect(x,wgt); };
        return func;
    }

    double ResBos::XSect(double *x, double wgt) {
        std::vector<double> Point(5);
        std::vector<TLorentzVector> momenta;
        double PSwt = ps->Wresph(x,2.5,Point,momenta);
        double Q = Point[0], qt = Point[1], y = Point[2], b = Point[5];
        if(qt > Q) return 0;
        if(2.4 < std::abs(y)) return 0;
        if(momenta[1].Pt() < 20 || momenta[2].Pt() < 20) return 0;
        if(fabs(momenta[1].Rapidity()) > 2.4 || fabs(momenta[2].Rapidity()) > 2.4) return 0;
        if(PSwt == 0) return 0;
        std::vector<double> resum = GetCalc(Q,qt,y);
        std::vector<double> MEPoint = {Q, Point[3], Point[4]};
        double MEwt = process -> ME(MEPoint,resum);
//        if(process -> WriteHist()) {
//            double theta = acos(tanh((momenta[1].Eta()-momenta[2].Eta())/2.0));
//            double phiStar = tan((M_PI-momenta[1].DeltaPhi(momenta[2]))/2.0)*sin(theta);
//            process -> FillHist(0,qt,MEwt*PSwt*wgt*wgtB);
//            process -> FillHist(2,b*qt,MEwt*PSwt*wgt*wgtB/Utility::BesJ0(b*qt));
//            process -> FillHist(3,phiStar,MEwt*PSwt*wgt*wgtB);
//            for(int i = 0; i < process -> GetVariations().size(); i++) {
//                std::vector<double> resumVar = GetResummationVegasVar(Q,qt,y,b,process -> GetVariation(i));
//                double MEwtVar = process -> ME(MEPoint, resumVar);
//                process -> FillHist(i+4,qt,MEwtVar*PSwt*wgt*wgtB);
//            }
//        }

        return MEwt*PSwt;
    }

    typedef ConvValues cv;
    ConvMap ResBos::CalcMap(int pid1, int pid2, double x1, double x2, double Q) const {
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
        convMap[cv::P1P2Fi] = hoppet -> GetConvolution(pid1,x1,Q,1,2);
        convMap[cv::P1P2Fj] = hoppet -> GetConvolution(pid2,x2,Q,1,2);
        convMap[cv::P2P1Fi] = hoppet -> GetConvolution(pid1,x1,Q,2,1);
        convMap[cv::P2P1Fj] = hoppet -> GetConvolution(pid2,x2,Q,2,1);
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
        if(process -> GetInitState() == InitialState::gg) {
            convMap[cv::G1Fi] = GetConvolution(0,x1,Q,Conv::G1);
            convMap[cv::G1Fj] = GetConvolution(0,x2,Q,Conv::G1);
            convMap[cv::G1P1Fi] = GetConvolution(0,x1,Q,Conv::G1P1);
            convMap[cv::G1P1Fj] = GetConvolution(0,x2,Q,Conv::G1P1);
        }

        if(scheme == Scheme::CFG) {
            int nf = pdf -> NF(Q);

            convMap[cv::C1Fi] += 0.5*process->H1()*convMap[cv::Fi];
            convMap[cv::C1Fj] += 0.5*process->H1()*convMap[cv::Fj];
            convMap[cv::C1P1Fi] += 0.5*process->H1()*convMap[cv::P1Fi];
            convMap[cv::C1P1Fj] += 0.5*process->H1()*convMap[cv::P1Fj];
            convMap[cv::C1P2Fi] += 0.5*process->H1()*convMap[cv::P2Fi];
            convMap[cv::C1P2Fj] += 0.5*process->H1()*convMap[cv::P2Fj];
            convMap[cv::C1P1P1Fi] += 0.5*process->H1()*convMap[cv::P1P1Fi];
            convMap[cv::C1P1P1Fj] += 0.5*process->H1()*convMap[cv::P1P1Fj];
            convMap[cv::C2Fi] += 0.5*process->H1()*convMap[cv::C1Fi]+0.5*(process->H2(nf)-0.5*pow(process->H1(),2))*convMap[cv::Fi];
            convMap[cv::C2Fj] += 0.5*process->H1()*convMap[cv::C1Fj]+0.5*(process->H2(nf)-0.5*pow(process->H1(),2))*convMap[cv::Fj];
            convMap[cv::C2P1Fi] += 0.5*process->H1()*convMap[cv::C1P1Fi]+0.5*(process->H2(nf)-0.5*pow(process->H1(),2))*convMap[cv::P1Fi];
            convMap[cv::C2P1Fj] += 0.5*process->H1()*convMap[cv::C1P1Fj]+0.5*(process->H2(nf)-0.5*pow(process->H1(),2))*convMap[cv::P1Fj];
        }

        return convMap;
    }

    double ResBos::GetConvolution(int pid, double x, double Q, Conv c) const {
        return conv -> GetConv(pid,x,Q,c);
    }


}
