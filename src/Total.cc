#include "ResBos/ResBos2.hh"
#include "ResBos/Total.hh"
#include "ResBos/Crossing.hh"
#include "ResBos/Process.hh"
#include "ResBos/Settings.hh"
#include "ResBos/QCDConst.hh"
#include "ResBos/Utility.hh"
#include "ResBos/Pdf.hh"

#include <chrono>

namespace ResBos{
    Registrar Total::registrar("tot",Total::Create);

    // Initialize the Total class
    Total::Total(const IO::Settings &s, Process::Process *p) : Resummation(s,p), Asymptotic(s,p) {
        process = p;
        gType = GridType::Tot;
    }

    void Total::CalcCrossing() {
//        for(int i = 0; i < 1500; i++) {
//            double Q = 80;
//            double y = 0;
//            double qt = 0.1+0.1*i;
//            std::vector<double> resum = GetResummation(Q,qt,y);
//            std::vector<double> asym = GetAsymptotic(Q,qt,y);
//            std::cout << qt << "  " << resum[0] << "  " << resum[2] << "  " << asym[0] << "  " << asym[2] << std::endl;
//        }
//        exit(-1);
        // Find W-A=0 points
        double Q = 80;
        auto start = std::chrono::system_clock::now();
        Brent crossing(this,Q,0,1);
        double result = crossing.CalcRoot(10,250);
        auto end = std::chrono::system_clock::now();
        std::chrono::duration<double> elapsed_seconds = end-start;
        std::vector<double> resum = GetResummation(Q,result,0);
        std::vector<double> asym = GetAsymptotic(Q,result,0);
        std::cout << Q << "  " << 0 << "  " << result << "  " << resum[0] << "  " << asym[0] << "  " << elapsed_seconds.count() << std::endl;
        start = std::chrono::system_clock::now();
        double yMax = GetYMax(Q,10*result);
        std::cout << yMax << std::endl;
        Brent crossing2(this,Q,yMax,1);
        result = crossing2.CalcRoot(30,250);
        end = std::chrono::system_clock::now();
        elapsed_seconds = end-start;
        resum = GetResummation(Q,result,yMax);
        asym = GetAsymptotic(Q,result,yMax);
        std::cout << Q << "  " << yMax << "  " << result << "  " << resum[0] << "  " << asym[0] << "  " << elapsed_seconds.count() << std::endl;
    }

    std::vector<Conv> Total::GetNeededConvs() const{
        std::vector<Conv> neededGrids;
        if(GetAsymOrder()>1 || GetCOrder()>0) {
            neededGrids.push_back(Conv::C1);
            neededGrids.push_back(Conv::C1P1);
            if(GetAsymOrder()>2 || GetCOrder()>1) {
                neededGrids.push_back(Conv::C2);
                neededGrids.push_back(Conv::C1P1P1);
                neededGrids.push_back(Conv::C1P2);
            }
        }
        return neededGrids;
    }

    std::vector<double> Total::GetCalcCrossing(double Q, double qT, double y) {
        std::vector<double> res = GetResummation(Q,qT,y);
        std::vector<double> asym = GetAsymptotic(Q,qT,y);
        for(int i = 0; i < res.size(); i++) {
            res[i] -= asym[i];
        }
        return res;
    }

    std::vector<double> Total::GetCalc(double Q, double qT, double y) {
        std::cout << "here1" << std::endl;
        CalcCrossing();
        std::cout << "here2" << std::endl;
        exit(-1);
        std::vector<double> res = GetResummation(Q,qT,y);
        std::vector<double> asym = GetAsymptotic(Q,qT,y);
        for(int i = 0; i < res.size(); i++) {
            res[i] -= asym[i];
            std::cout << Q << "  " << qT << "  " << y << "  " << res[i] << std::endl;
        }
        return res;
    }

    std::vector<double> Total::GetResummation(double Q, double qt, double y) {
        return Resummation::GetCalc(Q,qt,y);
    }

    std::vector<double> Total::GetAsymptotic(double Q, double qt, double y) {
        return Asymptotic::GetCalc(Q,qt,y);
    }
}
