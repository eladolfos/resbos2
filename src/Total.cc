#include "ResBos2.hh"
#include "Total.hh"
#include "Crossing.hh"
#include "Process.hh"
#include "Settings.hh"
#include "QCDConst.hh"
#include "Utility.hh"
#include "Pdf.hh"

namespace ResBos{
    Registrar Total::registrar("tot",Total::Create);

    // Initialize the Total class
    Total::Total(const IO::Settings &s, Process::Process *p) : Resummation(s,p), Asymptotic(s,p) {
        process = p;
        gType = GridType::Tot;
    }

    void Total::CalcCrossing() {
        // Find W-A=0 points
        Brent crossing(this,90,0);
        double result = crossing.CalcRoot(10,100);
        std::cout << result << std::endl;
        exit(-1);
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
        CalcCrossing();
        std::cout << "here" << std::endl;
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
