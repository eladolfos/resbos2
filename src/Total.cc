#include "ResBos2.hh"
#include "Resummation.hh"
#include "Asymptotic.hh"
#include "Total.hh"
#include "Settings.hh"
#include "QCDConst.hh"

namespace ResBos{
    Registrar Total::registrar("tot",Total::Create);

    // Initialize the Total class
    Total::Total(const IO::Settings &s, Process::Process *p) {
        process = p;
        gType = GridType::Tot;

        // Resummation related intialization
        SetAOrder(s.GetSetting<int>("AOrder"));
        SetBOrder(s.GetSetting<int>("BOrder"));
        SetCOrder(s.GetSetting<int>("COrder"));
        SetHOrder(s.GetSetting<int>("HOrder"));
        Q0 = s.GetSetting<double>("Q0");
        bMax = s.GetSetting<double>("bMax");
        SetC1(s.GetSetting<double>("C1")*QCD::B0);
        SetC1(s.GetSetting<double>("C2"));
        SetC1(s.GetSetting<double>("C3")*QCD::B0);
        
        std::string gees = s.GetSetting<std::string>("g");
        std::stringstream ss(gees);
        double i;
        while(ss>>i) {
            g.push_back(i);
            if(ss.peek() == ',' || ss.peek() == ' ') ss.ignore();
        }

        std::string nonPertStr = s.GetSetting<std::string>("NonPert");
        if(nonPertStr.compare("Gaussian") == 0) iNonPert = NonPertEnum::Gaussian;
        else if(nonPertStr.compare("BLNY") == 0) iNonPert = NonPertEnum::BLNY;
        else if(nonPertStr.compare("SIYY") == 0) iNonPert = NonPertEnum::SIYY;
        else throw std::runtime_error("Process: Invalid Non-pert function choice. Valid options can be found in the manual");

        // Asymptotic related intialization
        SetAsymOrder(s.GetSetting<int>("AsymOrder"));
        SetMuF(s.GetSetting<double>("muF"));
        SetMuR(s.GetSetting<double>("muR"));
    }

    std::vector<double> Total::GetCalc(double Q, double qT, double y) {
        std::vector<double> x = {0};
        return x;
    }
}
