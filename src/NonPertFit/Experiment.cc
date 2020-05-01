#include "NonPertFit/Experiment.hh"
#include "ResBos/ResBos.hh"
#include "ResBos/Utility.hh"

double Simpson(const size_t& nx, const double& dx, const std::vector<double>& f, double& err) {
    double simp, errd, trpz;
    size_t ms = 0;
    if(dx <= 0) return 0;
    if(nx <= 1) simp = 0;
    else if(nx == 2) {
        simp = (f[0]+f[1])/2.0;
        errd = (f[0]-f[1])/2.0;
    } else {
        ms = nx % 2; 

        double add = 0;
        size_t nz = nx;
        if(ms == 0) {
            add = (9.0*f[nx-1]+19.0*f[nx-2]-5*f[nx-3]+f[nx-4])/24.0;
            nz--;
        }

        if(nz == 3) {
            simp = (f[0]+4*f[1]+f[2])/3.0;
            trpz = (f[0]+2*f[1]+f[3])/2.0;
        } else {
            double se = f[1];
            double s0 = 0;
            size_t nm1 = nz - 1;
            for(size_t i = 3; i < nm1; i = i + 2) {
                size_t im1 = i - 1;
                se += f[i];
                s0 += f[im1];
            }
            simp = (f[0]+4*se+2*s0+f[nz-1])/3.0;
            trpz = (f[0]+2*se+2*s0+f[nz-1])/2.0;
        }

        errd = trpz - simp;
        simp = simp + add;
    }

    if(fabs(simp) > 1E-10) err = errd/simp;
    else err = 0.0;

    simp *= dx;

    return simp;
}

Experiment::Experiment() {
    resbos = std::shared_ptr<ResBos::ResBos>(new ResBos::ResBos());
}

Experiment::Experiment(const ExpType &experiment_, const std::string &beam, const double &ecm,
                       const std::vector<double> &g, const int &id_, const double &yPz_) 
    : experiment(experiment_), id(id_), yPz(yPz_) {
    // Setup Settings
    resbos = std::shared_ptr<ResBos::ResBos>(new ResBos::ResBos());
    IO::Settings settings;
    settings.AddSetting("GF","1.1663787E-5");
    settings.AddSetting("AlphaEMOrder","1");
    settings.AddSetting("AlphaEM0","0.00729735");
    settings.AddSetting("AlphaEMMZ","0.007763340902");
    settings.AddSetting("sinw2","0.2223");
    settings.AddSetting("gamW","2.035");
    settings.AddSetting("gamZ","2.421322");
    settings.AddSetting("gamT","0");
    settings.AddSetting("gamH","0.004");
    settings.AddSetting("AOrder","3");
    settings.AddSetting("BOrder","2");
    settings.AddSetting("COrder","1");
    settings.AddSetting("HOrder","1");
    settings.AddSetting("C1","1");
    settings.AddSetting("C2","1");
    settings.AddSetting("C3","1");
    settings.AddSetting("AsymOrder","1");
    settings.AddSetting("PertOrder","1");
    settings.AddSetting("muR","1");
    settings.AddSetting("muF","1");
    settings.AddSetting("NonPert","BLNY");
    settings.AddSetting("Scale", "MT");
    settings.AddSetting("bMax", "0.5");
    settings.AddSetting("Q0", "1.55");
    std::string gees = "";
    for(size_t i = 0; i < g.size(); ++i) {
        gees += std::to_string(g[i]);
        if(i != g.size()-1) gees += ", ";
    }
    settings.AddSetting("g",gees);
    settings.AddSetting("Scheme","CSS");
    settings.AddSetting("KinematicCorrection","false");

    // Setup PDFs
    Utility::PDF* pdf = new Utility::PDF("CT18nnlo",0,&settings); 
    std::map<std::thread::id,Utility::PDF*> pdfs;
    pdfs[std::this_thread::get_id()] = pdf;
    Utility::Hoppet* hoppet = new Utility::Hoppet(pdf -> GetPDF(), settings.GetSetting<double>("mc"),
            settings.GetSetting<double>("mb"), settings.GetSetting<double>("mt"));

    // Setup beams
    std::pair<Beam::Beam*, Beam::Beam*> beams = Beam::Beam::MakeBeams(beam,ecm);
    beams.first -> SetPDF(pdf);
    beams.second -> SetPDF(pdf);
    beams.first -> SetHoppet(hoppet);
    beams.second -> SetHoppet(hoppet);
    resbos -> SetBeams(beams);

    // Setup the process
    std::string processName;
    switch(experiment) {
        case ExpType::Collider:
        case ExpType::ColliderShape:
            processName = "Z0";
            break;
        case ExpType::Fixed1:
        case ExpType::Fixed2:
            processName = "A0";
            break;
    }
    std::unique_ptr<ResBos::Process> process = ResBos::ProcessFactory::Instance().Create(
        processName,resbos,settings);
    process -> Initialize(settings);
    resbos -> SetProcess(std::move(process));


    // Setup the calculation class
    auto resum = ResBos::CalculationFactory::Instance().Create("Resummation");
    asym = ResBos::CalculationFactory::Instance().Create("Asymptotic");
    pert = ResBos::CalculationFactory::Instance().Create("Perturbative");
    resum -> Initialize(&settings, resbos);
    asym -> Initialize(&settings, resbos);
    pert -> Initialize(&settings, resbos);
    resbos -> SetCalculation(std::move(resum));

    // Setup the convolutions only for the first experiment since the rest can reuse
    static Beam::Convolution *conv;
    if(!conv) {
        conv = new Beam::Convolution(resbos, pdf, hoppet, true,
                resbos -> GetCalculation() -> GetCOrder(), 
                resbos -> GetCalculation() -> GetScheme(), 
                resbos -> GetCalculation() -> GetC1(),
                resbos -> GetCalculation() -> GetC2(), 
                resbos -> GetCalculation() -> GetC3());
        conv -> SetPDFs(pdfs);
        std::vector<Conv> convEnums = {
            Conv::C1, Conv::C1P1, Conv::C1P1P1, Conv::C1P2, Conv::C2
        };

        for(auto convEnum : convEnums) {
            if(!conv -> LoadGrid(convEnum)) {
                conv -> GenerateGrid(convEnum);
                conv -> SaveGrid(convEnum);
            }
        }

        conv -> GenerateGrid(Conv::C);
    }

    // Add convolution results to the beam class
    beams.first -> SetConvolution(conv);
    beams.second -> SetConvolution(conv);
}

double Experiment::GetPrediction(const double &QMin, const double &QMax,
                                 const double &pT, const double &Norm) {
    double result = 0;
    if(experiment == ExpType::Collider) {
        const double ymax = 4.0;
        const double ymin = 0.0;
        const double DelY = ymax - ymin;
        const size_t yrange = 10;
        const double dy = DelY/(yrange-1);
        double err;
        // Only calculate Y Piece if it hasn't been calculated yet
        if(pT > 1.5) {
            auto it = yResults.find(std::make_pair(QMax,pT));
            if(it != yResults.end()) {
                result += it -> second;
            }else {
                std::vector<double> SigY(yrange);
                for(size_t i = 0; i < yrange; ++i) {
                    double y = ymin + static_cast<int>(i)*dy;
                    std::vector<double> tmpPert = pert -> GetCalc(QMin,pT,y);
                    std::vector<double> tmpAsym = asym -> GetCalc(QMin,pT,y);
                    SigY[i] = tmpPert[0] - tmpAsym[0];
                }
                yResults[std::make_pair(QMax,pT)] = Simpson(yrange, dy, SigY, err);
                result += yResults[std::make_pair(QMax,pT)];
            }
        }

        std::vector<double> SigW(yrange);
        for(size_t i = 0; i < yrange; ++i) {
            double y = ymin + static_cast<int>(i)*dy;
            std::vector<double> tmp = resbos -> GetCalculation() -> GetCalc(QMin,pT,y);
            SigW[i] = tmp[0];
        }
        result += Simpson(yrange, dy, SigW, err);

        return 2.0*result*Norm;
    } else if(experiment == ExpType::Fixed1) {
        const size_t NQQ = 10;
        const double DelQQ = QMax*QMax - QMin*QMin;
        const double dQQ = DelQQ/(NQQ-1);
        double energy, y;
        // Only calculate Y Piece if it hasn't been calculated yet
        if(pT > 1.5) {
            auto it = yResults.find(std::make_pair(QMax,pT));
            if(it != yResults.end()) 
                result += it -> second;
            else {
                std::vector<double> SigY(NQQ);
                for(size_t i = 0; i < NQQ; i++) {
                    double Q = sqrt(QMin*QMin+static_cast<int>(i)*dQQ);
                    if(id == 2) {
                        energy = sqrt(pT*pT+Q*Q+yPz*yPz);
                        y = 0.5*log((energy+yPz)/(energy-yPz));
                    } else {
                        y = yPz;
                    }
                    std::vector<double> tmpPert = pert -> GetCalc(Q,pT,y);
                    std::vector<double> tmpAsym = asym -> GetCalc(Q,pT,y);
                    SigY[i] = tmpPert[0] - tmpAsym[0];
                }
                double err;
                yResults[std::make_pair(QMax,pT)] = Simpson(NQQ,dQQ,SigY,err)/2.0/M_PI/pT;
                result += yResults[std::make_pair(QMax,pT)];
            }
        }
        std::vector<double> SigW(NQQ);
        for(size_t i = 0; i < NQQ; i++) {
            double Q = sqrt(QMin*QMin+static_cast<int>(i)*dQQ);
            if(id == 2) {
                energy = sqrt(pT*pT+Q*Q+yPz*yPz);
                y = 0.5*log((energy+yPz)/(energy-yPz));
            } else {
                y = yPz;
            }
            std::vector<double> tmp = resbos -> GetCalculation() -> GetCalc(Q,pT,y);
            SigW[i] = tmp[0];
        }
        double err;
        return result + Simpson(NQQ,dQQ,SigW,err)/2.0/M_PI/pT;
    } else if(experiment == ExpType::Fixed2) {
        const size_t Ny = 10;
        const size_t NQQ = 10;
        const double ymax = 2.5;
        const double ymin = 0.0;
        const double DelY = ymax - ymin;
        const double dy = DelY/(Ny-1);
        // const double yrange = Ny;
        const double DelQQ = QMax*QMax-QMin*QMin;
        const double dQQ = DelQQ/(NQQ-1);
        double err;
        // Only calculate Y Piece if it hasn't been calculated yet
        if(pT > 1.5) {
            auto it = yResults.find(std::make_pair(QMax,pT));
            if(it != yResults.end()) 
                result += it -> second;
            else {
                std::vector<double> SigY(NQQ);
                for(size_t i = 0; i < NQQ; i++) {
                    std::vector<double> SigY1(Ny);
                    double Q = sqrt(QMin*QMin+static_cast<int>(i)*dQQ);
                    for(size_t j = 0; j < Ny; j++) {
                        double y = ymin + static_cast<int>(j)*dy;
                        std::vector<double> tmpPert = pert -> GetCalc(Q,pT,y);
                        std::vector<double> tmpAsym = asym -> GetCalc(Q,pT,y);
                        SigY[i] = tmpPert[0] - tmpAsym[0];
                    }
                    SigY[i] = Simpson(Ny,dy,SigY1,err);
                }
                yResults[std::make_pair(QMax,pT)] = Simpson(NQQ,dQQ,SigY,err)/pT;
                result += yResults[std::make_pair(QMax,pT)];
            }
        }
        std::vector<double> SigW(NQQ);
        for(size_t i = 0; i < NQQ; i++) {
            std::vector<double> SigW1(Ny);
            double Q = sqrt(QMin*QMin+static_cast<int>(i)*dQQ);
            for(size_t j = 0; j < Ny; j++) {
                double y = ymin + static_cast<int>(j)*dy;
                std::vector<double> tmp = resbos -> GetCalculation() -> GetCalc(Q,pT,y);
                SigW1[j] = tmp[0];
            }
            SigW[i] = Simpson(Ny,dy,SigW1,err);
        }
        return result + Simpson(NQQ,dQQ,SigW,err)/pT;
    } else {
        throw std::runtime_error("Experiment type non-implemented");
    }
}
