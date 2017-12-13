#include "ResBos2.hh"
#include "Total.hh"
#include "Crossing.hh"
#include "Process.hh"
#include "Settings.hh"
#include "QCDConst.hh"
#include "Utility.hh"
#include "Pdf.hh"

#include <chrono>

namespace ResBos{
    Registrar Total::registrar("tot",Total::Create);

    // Initialize the Total class
    Total::Total(const IO::Settings &s, Process::Process *p) : Resummation(s,p), Asymptotic(s,p) {
        process = p;
        gType = GridType::Tot;
    }

    void Total::CalcCrossing() {
        // Find W-A=0 points
        for(int i = 0; i < 6; i++) {
            for(int j = 0; j < 6; j++) {
                double Q = 60+10*i;
                double y = 0.2*j;
                auto start = std::chrono::system_clock::now();
                Brent crossing(this,Q,y);
                double result = crossing.CalcRoot(15,150);
                auto end = std::chrono::system_clock::now();
                std::chrono::duration<double> elapsed_seconds = end-start;
                std::vector<double> resum = GetResummation(Q,result,y);
                std::vector<double> asym = GetAsymptotic(Q,result,y);
                std::cout << Q << "  " << y << "  " << result << "  " << resum[0] << "  " << asym[0] << "  " << elapsed_seconds.count() << std::endl;
            }
        }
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
