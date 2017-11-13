#include "ResBos2.hh"
#include "Process.hh"
#include "PhaseSpace.hh"
#include "Pdf.hh"
#include "HoppetInterface.hh"
#include "Convolution.hh"
#include "GridIO.hh"

namespace ResBos {
    ResBos::ResBos() {}

    ResBos::ResBos(const IO::Settings &s, Process::Process *p) : process(p) {

    }

    void ResBos::Setup(const IO::Settings &s, std::map<std::thread::id,Utility::PDF*> pdfs) {
        //Check if the grid has already been generated to save computation time
        IO::GridIO gridIO(s);
        if(gridIO.FindGrid3D(gType)) {
            grid=gridIO.LoadGrid3D();
        } else {
            // Calculate the needed convolution grids if needed
            convolution = new Convolution(s.GetSetting<int>("COrder"),GetScheme(),this,s);
            std::vector<Conv> convs = {Conv::C1,Conv::C1P1,Conv::C1P1P1,Conv::C1P2,Conv::C2,Conv::C2P1};

            //Check for each grid before generating it. If it exists load it instead
            for(auto conv : convs) {
                if(gridIO.FindGrid2D(conv)) {
                    convolution->SetHoppet(hoppet);
                    convolution->SetGrid(conv,gridIO.LoadGrid2D());
                } else {
                    convolution->GenerateGrid(process,pdfs,hoppet,conv);
                    gridIO.SaveGrid2D(convolution->GetGrid(conv));
                }
            }
            convolution->GenerateGrid(process,pdfs,hoppet,Conv::C);
//            if(settings.KeyExisits("ScaleVar") || settings.KeyExisits("PDFVar")) process -> SetVariations(GetVariations(settings,process,hoppet,convolution));
//            process -> InitHist();
            delete pool;

            // Test calculation
            std::vector<double> result = GetCalc(60.0,1.004,-2.8);
            std::cout << result[0] << "  " << result[2] << std::endl;

            // Generate the grid 
            Grid3D grids = GridGen();
        }

    }

    double ResBos::GetYMax(double Q, double qt) {
        double t1 = pow(process->ECM(),2);
        double t2 = sqrt(qt*qt+Q*Q);
        double t3 = 2*process->ECM()*t2;

        return acosh(t1/t3);
    }

    double ResBos::H(const int order, const double Q) { 
        if(order == 0) return 1;
        else if(order == 1) return 1+pdf->Alpi(Q)*process->H1();
        else if(order == 2) return 1+pdf->Alpi(Q)*(process->H1()+pdf->Alpi(Q)*process->H2(Q));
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
        return convolution -> GetConv(pid,x,Q,c);
    }


}
