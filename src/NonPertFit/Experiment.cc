#include "NonPertFit/Experiment.hh"
#include "NonPertFit/NonPertFit.hh"
#include "ResBos/ResBos.hh"
#include "ResBos/Utility.hh"
#include "ResBos/Brent.hh"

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
            trpz = (f[0]+2*f[1]+f[2])/2.0;
        } else {
            double se = f[1];
            double s0 = 0;
            size_t nm1 = nz - 1;
            for(size_t i = 3; i < nm1; i += 2) {
                se += f[i];
                s0 += f[i-1];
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

void Experiment::Init() {
    // Setup PDFs
    Utility::PDF* pdf = new Utility::PDF(NonPertFit::global_settings.get()); 
    std::map<std::thread::id,Utility::PDF*> pdfs;
    pdfs[std::this_thread::get_id()] = pdf;
    Utility::Hoppet* hoppet = new Utility::Hoppet(pdf -> GetPDF());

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
        case ExpType::ColliderRapidity:
        case ExpType::ColliderRapidity1:
        case ExpType::ColliderRapidity2:
        case ExpType::ColliderRapidity3:
        case ExpType::ColliderRapidity4:
        case ExpType::ColliderRapidity5:
        case ExpType::ColliderRapidity6:
            processName = "Z0";
            break;
        case ExpType::Fixed1:
        case ExpType::Fixed2:
            processName = "A0";
            break;
    }
    std::unique_ptr<ResBos::Process> process = ResBos::ProcessFactory::Instance().Create(
        processName,resbos,*NonPertFit::global_settings);
    process -> Initialize(*NonPertFit::global_settings);
    resbos -> SetProcess(std::move(process));


    // Setup the calculation class
    auto resum = ResBos::CalculationFactory::Instance().Create("Resummation");
    asym = ResBos::CalculationFactory::Instance().Create("Asymptotic");
    pert = ResBos::CalculationFactory::Instance().Create("Perturbative");
    resum -> Initialize(NonPertFit::global_settings.get(), resbos);
    asym -> Initialize(NonPertFit::global_settings.get(), resbos);
    pert -> Initialize(NonPertFit::global_settings.get(), resbos);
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

Experiment::Experiment(const ExpType &experiment_, const std::string &beam_, const double &ecm_,
                       const size_t &id_, const double &yPz_) 
    : experiment(experiment_), beam(beam_), ecm(ecm_), id(id_), yPz(yPz_) {

    // Setup Settings
    resbos = std::shared_ptr<ResBos::ResBos>(new ResBos::ResBos());

    // Setup PDFs
    Utility::PDF* pdf = new Utility::PDF("CT18nnlo",0,NonPertFit::global_settings.get()); 
    std::map<std::thread::id,Utility::PDF*> pdfs;
    pdfs[std::this_thread::get_id()] = pdf;
    Utility::Hoppet* hoppet = new Utility::Hoppet(pdf -> GetPDF());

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
        case ExpType::ColliderRapidity:
        case ExpType::ColliderRapidity1:
        case ExpType::ColliderRapidity2:
        case ExpType::ColliderRapidity3:
        case ExpType::ColliderRapidity4:
        case ExpType::ColliderRapidity5:
        case ExpType::ColliderRapidity6:
            processName = "Z0";
            break;
        case ExpType::Fixed1:
        case ExpType::Fixed2:
            processName = "A0";
            break;
    }
    std::unique_ptr<ResBos::Process> process = ResBos::ProcessFactory::Instance().Create(
        processName,resbos,*NonPertFit::global_settings);
    process -> Initialize(*NonPertFit::global_settings);
    resbos -> SetProcess(std::move(process));


    // Setup the calculation class
    auto resum = ResBos::CalculationFactory::Instance().Create("Resummation");
    asym = ResBos::CalculationFactory::Instance().Create("Asymptotic");
    pert = ResBos::CalculationFactory::Instance().Create("Perturbative");
    resum -> Initialize(NonPertFit::global_settings.get(), resbos);
    asym -> Initialize(NonPertFit::global_settings.get(), resbos);
    pert -> Initialize(NonPertFit::global_settings.get(), resbos);
    resbos -> SetCalculation(std::move(resum));

    if(experiment == ExpType::Collider)
        resum -> IncludeY() = false;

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
                                 const double &pT, const double &ykIn, bool reset) {
    double result = 0;

    // Set yk to zero if yk is set to false
    double ykVal = 1.0;
    if(yk) ykVal = ykIn;

    if(experiment == ExpType::Collider) {
        const double ymax = resbos -> GetCalculation() -> GetYMax(QMax, pT);
        const double ymin = 0.0;
        const double DelY = ymax - ymin;
        const size_t yrange = 10;
        const double dy = DelY/(yrange);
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
                    std::vector<double> tmpPert = pert -> GetCalc(QMax,pT,y);
                    std::vector<double> tmpAsym = asym -> GetCalc(QMax,pT,y);
                    SigY[i] = tmpPert[0] - tmpAsym[0];
                }
                yResults[std::make_pair(QMax,pT)] = Simpson(yrange, dy, SigY, err)*ykVal;
                result += yResults[std::make_pair(QMax,pT)];
            }
        }

        if(yMean[std::make_pair(QMax, pT)] == 0) {
            std::vector<double> SigW(yrange);
            for(size_t i = 0; i < yrange; ++i) {
                auto y = ymin + static_cast<int>(i)*dy;
                std::vector<double> tmp = resbos -> GetCalculation() -> GetCalc(QMax,pT,y);
                SigW[i] = tmp[0];
            }
            auto resum = Simpson(yrange, dy, SigW, err);
            auto yCrossing = [&](double yGuess) {
                auto tmp = resbos -> GetCalculation() -> GetCalc(QMax, pT, yGuess);
                return tmp[0]*DelY - resum;
            };

            Brent brent{yCrossing};
            try{
                yMean[std::make_pair(QMax, pT)] = brent.CalcRoot(ymin, ymax);
                if(yMean[std::make_pair(QMax,pT)] != yMean[std::make_pair(QMax,pT)])
                    yMean[std::make_pair(QMax,pT)] = 0;
            } catch (std::runtime_error &e) {
                yMean[std::make_pair(QMax, pT)] = 0;
            }
            result += resum;
        } else {
            auto resum = resbos -> GetCalculation() -> GetCalc(QMax, pT, yMean[std::make_pair(QMax, pT)]);
            result += resum[0]*DelY;
        }

        return 2.0*result;
    } else if(experiment == ExpType::Fixed1) {
        constexpr size_t NQQ = 10;
        const double DelQQ = QMax*QMax - QMin*QMin;
        const double dQQ = DelQQ/(NQQ);
        double energy, y, err;
        // Only calculate Y Piece if it hasn't been calculated yet
        if(pT > 0) {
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
                yResults[std::make_pair(QMax,pT)] = Simpson(NQQ,dQQ,SigY,err)/2.0/M_PI/pT*ykVal;
                result += yResults[std::make_pair(QMax,pT)];
            }
        }
        
        if(QMean[std::make_pair(QMax, pT)] == 0 || reset) {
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
            auto resum = Simpson(NQQ, dQQ, SigW, err);
            auto yCrossing = [&](double QGuess) {
                auto tmp = resbos -> GetCalculation() -> GetCalc(QGuess, pT, y);
                return tmp[0]*DelQQ - resum;
            };

            Brent brent{yCrossing};
            try {
                QMean[std::make_pair(QMax, pT)] = brent.CalcRoot(QMin, QMax);
                if(QMean[std::make_pair(QMax,pT)] != QMean[std::make_pair(QMax,pT)])
                    QMean[std::make_pair(QMax,pT)] = 0;
            } catch (std::runtime_error &e) {
                QMean[std::make_pair(QMax, pT)] = 0.0;
            }
            result += resum/2.0/M_PI/pT;
        } else {
            const double Q = QMean[std::make_pair(QMax, pT)];
            if(id == 2) {
                energy = sqrt(pT*pT+Q*Q+yPz*yPz);
                y = 0.5*log((energy+yPz)/(energy-yPz));
            } else {
                y = yPz;
            }
            auto resum = resbos -> GetCalculation() -> GetCalc(Q, pT, y);
            result += resum[0]*DelQQ/2.0/M_PI/pT;
        }

        return result;
    } else if(experiment == ExpType::Fixed2) {
        constexpr size_t Ny = 10;
        constexpr size_t NQQ = 10;
        const double ymax = resbos -> GetCalculation() -> GetYMax(QMax, pT);
        constexpr double ymin = 0.0;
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
                yResults[std::make_pair(QMax,pT)] = Simpson(NQQ,dQQ,SigY,err)/pT*ykVal;
                result += yResults[std::make_pair(QMax,pT)];
            }
        }
        std::vector<double> SigW(NQQ);
        for(size_t i = 0; i < NQQ; i++) {
            std::vector<double> SigW1(Ny);
            double Q = sqrt(QMin*QMin+static_cast<int>(i)*dQQ);
            if(yMean[std::make_pair(Q, pT)] == 0) {
                for(size_t j = 0; j < Ny; j++) {
                    double y = ymin + static_cast<int>(j)*dy;
                    std::vector<double> tmp = resbos -> GetCalculation() -> GetCalc(Q,pT,y);
                    SigW1[j] = tmp[0];
                }
                SigW[i] = Simpson(Ny,dy,SigW1,err);

                auto QCrossing = [&](double yGuess) {
                    auto tmp = resbos -> GetCalculation() -> GetCalc(Q, pT, yGuess);
                    return tmp[0]*DelY - SigW[i];
                };

                Brent brent{QCrossing};
                try {
                    yMean[std::make_pair(Q,pT)] = brent.CalcRoot(ymin, ymax);
                    if(yMean[std::make_pair(Q,pT)] != yMean[std::make_pair(Q,pT)])
                        yMean[std::make_pair(Q,pT)] = 0;
                } catch (std::runtime_error &e) {
                    yMean[std::make_pair(Q,pT)] = 0;
                }
            } else {
                const double y = yMean[std::make_pair(Q, pT)];
                auto tmp = resbos -> GetCalculation() -> GetCalc(Q, pT, y);
                SigW[i] = tmp[0]*DelY;
            }
        }
        result += Simpson(NQQ,dQQ,SigW,err)/pT;
        return result;
    } else if(experiment == ExpType::ColliderRapidity) {
        // Do calculation
        // return theory;
    } else if(experiment == ExpType::ColliderRapidity1) {
        const double ymax = 0.4;
        const double ymin = 0.0;
        const double DelY = ymax - ymin;
        const size_t yrange = 10;
        const double dy = DelY/(yrange);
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
                    std::vector<double> tmpPert = pert -> GetCalc(QMax,pT,y);
                    std::vector<double> tmpAsym = asym -> GetCalc(QMax,pT,y);
                    SigY[i] = tmpPert[0] - tmpAsym[0];
                }
                yResults[std::make_pair(QMax,pT)] = Simpson(yrange, dy, SigY, err)*ykVal;
                result += yResults[std::make_pair(QMax,pT)];
            }
        }

        if(yMean[std::make_pair(QMax, pT)] == 0) {
            std::vector<double> SigW(yrange);
            for(size_t i = 0; i < yrange; ++i) {
                auto y = ymin + static_cast<int>(i)*dy;
                std::vector<double> tmp = resbos -> GetCalculation() -> GetCalc(QMax,pT,y);
                SigW[i] = tmp[0];
            }
            auto resum = Simpson(yrange, dy, SigW, err);
            auto yCrossing = [&](double yGuess) {
                auto tmp = resbos -> GetCalculation() -> GetCalc(QMax, pT, yGuess);
                return tmp[0]*DelY - resum;
            };

            Brent brent{yCrossing};
            try{
                yMean[std::make_pair(QMax, pT)] = brent.CalcRoot(ymin, ymax);
                if(yMean[std::make_pair(QMax,pT)] != yMean[std::make_pair(QMax,pT)])
                    yMean[std::make_pair(QMax,pT)] = 0;
            } catch (std::runtime_error &e) {
                yMean[std::make_pair(QMax, pT)] = 0;
            }
            result += resum;
        } else {
            auto resum = resbos -> GetCalculation() -> GetCalc(QMax, pT, yMean[std::make_pair(QMax, pT)]);
            result += resum[0]*DelY;
        }

        return 2.0*result;
    } else if(experiment == ExpType::ColliderRapidity2) {
        const double ymax = 0.8;
        const double ymin = 0.4;
        const double DelY = ymax - ymin;
        const size_t yrange = 10;
        const double dy = DelY/(yrange);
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
                    std::vector<double> tmpPert = pert -> GetCalc(QMax,pT,y);
                    std::vector<double> tmpAsym = asym -> GetCalc(QMax,pT,y);
                    SigY[i] = tmpPert[0] - tmpAsym[0];
                }
                yResults[std::make_pair(QMax,pT)] = Simpson(yrange, dy, SigY, err)*ykVal;
                result += yResults[std::make_pair(QMax,pT)];
            }
        }

        if(yMean[std::make_pair(QMax, pT)] == 0) {
            std::vector<double> SigW(yrange);
            for(size_t i = 0; i < yrange; ++i) {
                auto y = ymin + static_cast<int>(i)*dy;
                std::vector<double> tmp = resbos -> GetCalculation() -> GetCalc(QMax,pT,y);
                SigW[i] = tmp[0];
            }
            auto resum = Simpson(yrange, dy, SigW, err);
            auto yCrossing = [&](double yGuess) {
                auto tmp = resbos -> GetCalculation() -> GetCalc(QMax, pT, yGuess);
                return tmp[0]*DelY - resum;
            };

            Brent brent{yCrossing};
            try{
                yMean[std::make_pair(QMax, pT)] = brent.CalcRoot(ymin, ymax);
                if(yMean[std::make_pair(QMax,pT)] != yMean[std::make_pair(QMax,pT)])
                    yMean[std::make_pair(QMax,pT)] = 0;
            } catch (std::runtime_error &e) {
                yMean[std::make_pair(QMax, pT)] = 0;
            }
            result += resum;
        } else {
            auto resum = resbos -> GetCalculation() -> GetCalc(QMax, pT, yMean[std::make_pair(QMax, pT)]);
            result += resum[0]*DelY;
        }

        return 2.0*result;
    } else if(experiment == ExpType::ColliderRapidity3) {
        const double ymax = 1.2;
        const double ymin = 0.8;
        const double DelY = ymax - ymin;
        const size_t yrange = 10;
        const double dy = DelY/(yrange);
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
                    std::vector<double> tmpPert = pert -> GetCalc(QMax,pT,y);
                    std::vector<double> tmpAsym = asym -> GetCalc(QMax,pT,y);
                    SigY[i] = tmpPert[0] - tmpAsym[0];
                }
                yResults[std::make_pair(QMax,pT)] = Simpson(yrange, dy, SigY, err)*ykVal;
                result += yResults[std::make_pair(QMax,pT)];
            }
        }

        if(yMean[std::make_pair(QMax, pT)] == 0) {
            std::vector<double> SigW(yrange);
            for(size_t i = 0; i < yrange; ++i) {
                auto y = ymin + static_cast<int>(i)*dy;
                std::vector<double> tmp = resbos -> GetCalculation() -> GetCalc(QMax,pT,y);
                SigW[i] = tmp[0];
            }
            auto resum = Simpson(yrange, dy, SigW, err);
            auto yCrossing = [&](double yGuess) {
                auto tmp = resbos -> GetCalculation() -> GetCalc(QMax, pT, yGuess);
                return tmp[0]*DelY - resum;
            };

            Brent brent{yCrossing};
            try{
                yMean[std::make_pair(QMax, pT)] = brent.CalcRoot(ymin, ymax);
                if(yMean[std::make_pair(QMax,pT)] != yMean[std::make_pair(QMax,pT)])
                    yMean[std::make_pair(QMax,pT)] = 0;
            } catch (std::runtime_error &e) {
                yMean[std::make_pair(QMax, pT)] = 0;
            }
            result += resum;
        } else {
            auto resum = resbos -> GetCalculation() -> GetCalc(QMax, pT, yMean[std::make_pair(QMax, pT)]);
            result += resum[0]*DelY;
        }

        return 2.0*result;
    } else if(experiment == ExpType::ColliderRapidity4) {
        const double ymax = 1.6;
        const double ymin = 1.2;
        const double DelY = ymax - ymin;
        const size_t yrange = 10;
        const double dy = DelY/(yrange);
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
                    std::vector<double> tmpPert = pert -> GetCalc(QMax,pT,y);
                    std::vector<double> tmpAsym = asym -> GetCalc(QMax,pT,y);
                    SigY[i] = tmpPert[0] - tmpAsym[0];
                }
                yResults[std::make_pair(QMax,pT)] = Simpson(yrange, dy, SigY, err)*ykVal;
                result += yResults[std::make_pair(QMax,pT)];
            }
        }

        if(yMean[std::make_pair(QMax, pT)] == 0) {
            std::vector<double> SigW(yrange);
            for(size_t i = 0; i < yrange; ++i) {
                auto y = ymin + static_cast<int>(i)*dy;
                std::vector<double> tmp = resbos -> GetCalculation() -> GetCalc(QMax,pT,y);
                SigW[i] = tmp[0];
            }
            auto resum = Simpson(yrange, dy, SigW, err);
            auto yCrossing = [&](double yGuess) {
                auto tmp = resbos -> GetCalculation() -> GetCalc(QMax, pT, yGuess);
                return tmp[0]*DelY - resum;
            };

            Brent brent{yCrossing};
            try{
                yMean[std::make_pair(QMax, pT)] = brent.CalcRoot(ymin, ymax);
                if(yMean[std::make_pair(QMax,pT)] != yMean[std::make_pair(QMax,pT)])
                    yMean[std::make_pair(QMax,pT)] = 0;
            } catch (std::runtime_error &e) {
                yMean[std::make_pair(QMax, pT)] = 0;
            }
            result += resum;
        } else {
            auto resum = resbos -> GetCalculation() -> GetCalc(QMax, pT, yMean[std::make_pair(QMax, pT)]);
            result += resum[0]*DelY;
        }

        return 2.0*result;
    } else if(experiment == ExpType::ColliderRapidity5) {
        const double ymax = 2.0;
        const double ymin = 1.6;
        const double DelY = ymax - ymin;
        const size_t yrange = 10;
        const double dy = DelY/(yrange);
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
                    std::vector<double> tmpPert = pert -> GetCalc(QMax,pT,y);
                    std::vector<double> tmpAsym = asym -> GetCalc(QMax,pT,y);
                    SigY[i] = tmpPert[0] - tmpAsym[0];
                }
                yResults[std::make_pair(QMax,pT)] = Simpson(yrange, dy, SigY, err)*ykVal;
                result += yResults[std::make_pair(QMax,pT)];
            }
        }

        if(yMean[std::make_pair(QMax, pT)] == 0) {
            std::vector<double> SigW(yrange);
            for(size_t i = 0; i < yrange; ++i) {
                auto y = ymin + static_cast<int>(i)*dy;
                std::vector<double> tmp = resbos -> GetCalculation() -> GetCalc(QMax,pT,y);
                SigW[i] = tmp[0];
            }
            auto resum = Simpson(yrange, dy, SigW, err);
            auto yCrossing = [&](double yGuess) {
                auto tmp = resbos -> GetCalculation() -> GetCalc(QMax, pT, yGuess);
                return tmp[0]*DelY - resum;
            };

            Brent brent{yCrossing};
            try{
                yMean[std::make_pair(QMax, pT)] = brent.CalcRoot(ymin, ymax);
                if(yMean[std::make_pair(QMax,pT)] != yMean[std::make_pair(QMax,pT)])
                    yMean[std::make_pair(QMax,pT)] = 0;
            } catch (std::runtime_error &e) {
                yMean[std::make_pair(QMax, pT)] = 0;
            }
            result += resum;
        } else {
            auto resum = resbos -> GetCalculation() -> GetCalc(QMax, pT, yMean[std::make_pair(QMax, pT)]);
            result += resum[0]*DelY;
        }

        return 2.0*result;
    } else if(experiment == ExpType::ColliderRapidity6) {
        const double ymax = 2.4;
        const double ymin = 2.0;
        const double DelY = ymax - ymin;
        const size_t yrange = 10;
        const double dy = DelY/(yrange);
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
                    std::vector<double> tmpPert = pert -> GetCalc(QMax,pT,y);
                    std::vector<double> tmpAsym = asym -> GetCalc(QMax,pT,y);
                    SigY[i] = tmpPert[0] - tmpAsym[0];
                }
                yResults[std::make_pair(QMax,pT)] = Simpson(yrange, dy, SigY, err)*ykVal;
                result += yResults[std::make_pair(QMax,pT)];
            }
        }

        if(yMean[std::make_pair(QMax, pT)] == 0) {
            std::vector<double> SigW(yrange);
            for(size_t i = 0; i < yrange; ++i) {
                auto y = ymin + static_cast<int>(i)*dy;
                std::vector<double> tmp = resbos -> GetCalculation() -> GetCalc(QMax,pT,y);
                SigW[i] = tmp[0];
            }
            auto resum = Simpson(yrange, dy, SigW, err);
            auto yCrossing = [&](double yGuess) {
                auto tmp = resbos -> GetCalculation() -> GetCalc(QMax, pT, yGuess);
                return tmp[0]*DelY - resum;
            };

            Brent brent{yCrossing};
            try{
                yMean[std::make_pair(QMax, pT)] = brent.CalcRoot(ymin, ymax);
                if(yMean[std::make_pair(QMax,pT)] != yMean[std::make_pair(QMax,pT)])
                    yMean[std::make_pair(QMax,pT)] = 0;
            } catch (std::runtime_error &e) {
                yMean[std::make_pair(QMax, pT)] = 0;
            }
            result += resum;
        } else {
            auto resum = resbos -> GetCalculation() -> GetCalc(QMax, pT, yMean[std::make_pair(QMax, pT)]);
            result += resum[0]*DelY;
        }

        return 2.0*result;
    } else {
        throw std::runtime_error("Experiment type non-implemented");
    }
}
