#include "Fit.hh"
#include "ProcessFactory.hh"
#include "Process.hh"
#include "Pdf.hh"
#include "HoppetInterface.hh"

#include <future>

// Vector to store the experiments to be fitted
std::vector<Experiment*> experimentList;

double smpsna(int n, double dx, std::vector<double> f, double err) {
    // Function preforming a fixed Simpson integration
    // The reason we use Simpson here is to ensure that the choice of points to evaluate at does not effect the fitting procedure
    double simp, errd, add, tprz;
    double se, so, smpsna;
    int ms, nz, nm1, im1;
    double tiny = 1E-25;
    if(dx < 0) return 0;
    if(n < 0 || n > 1000) simp = 0;
    else if(n == 1) simp = 0;
    else if(n == 2) {
        simp = (f[0] + f[1])/2.0;
        errd = (f[0] - f[1])/2.0;
    } else {
        ms = n%2;
        if(ms == 0) {
            add = (9.0*f[n-1]+19.0*f[n-2]-5.0*f[n-3]+f[n-4])/24.0;
            nz = n - 1;
        } else {
            add = 0;
            nz = n;
        }

        if(nz == 3) {
            simp = (f[0] + 4.0*f[1] + f[2])/3.0;
            tprz = (f[0] + 2.0*f[1] + f[2])/2.0;
        } else {
            se = f[1];
            so = 0;
            nm1 = nz - 1;
            for(int i = 3; i < nm1; i+= 2) {
                im1 = i -1;
                se += f[i];
                so += f[im1];
            }
            simp = (f[0] + 4.0*se + 2.0*so + f[nz-1])/3.0;
            tprz = (f[0] + 2.0*(se+so) + f[nz-1])/2.0;
        }

        errd = tprz - simp;
        simp = simp + add;
    }

    smpsna = simp*dx;

    if(std::abs(simp) > tiny) {
        err = errd/simp;
    } else err = 0;

    return smpsna;
}

Experiment::Experiment(std::string name, Settings *s) {
    // PDF Initialization
    pdf = new PDF(s);

    fstream data;
    std::cout << "Initializing data for: " << name << std::endl;
    name.insert(0,"./data12e/");
    data.open(name.c_str());
    std::string dummy;

    if(name.find("E288") != std::string::npos) {
        id = 1;
        frac_n = 0.6;
        p = ProcessFactory::Get() -> CreateProcess("A0");
        iBeam = 1;
    } else if (name.find("E605") != std::string::npos) {
        id = 2;
        frac_n = 0.6;
        p = ProcessFactory::Get() -> CreateProcess("A0");
        iBeam = 1;
    } else if (name.find("R209") != std::string::npos) {
        id = 3;
        frac_n = 0;
        p = ProcessFactory::Get() -> CreateProcess("A0");
        iBeam = 1;
    } else if (name.find("D0z1") != std::string::npos) {
        id = 4;
        frac_n = 0;
        p = ProcessFactory::Get() -> CreateProcess("Z0");
        iBeam = -1;
    } else if (name.find("D0z2") != std::string::npos) {
        id = 5;
        frac_n = 0;
        p = ProcessFactory::Get() -> CreateProcess("Z0");
        iBeam = -1;
    } else if (name.find("CDFz1") != std::string::npos) {
        id = 6;
        frac_n = 0;
        p = ProcessFactory::Get() -> CreateProcess("Z0");
        iBeam = -1;
    } else if (name.find("CDFz2") != std::string::npos) {
        id = 7;
        frac_n = 0;
        p = ProcessFactory::Get() -> CreateProcess("Z0");
        iBeam = -1;
    } else if (name.find("ATLAS") != std::string::npos) {
        id = 8;
        frac_n = 0;
        p = ProcessFactory::Get() -> CreateProcess("Z0");
        iBeam = 1;
    } else if (name.find("CMS") != std::string::npos) {
        id = 9;
        frac_n = 0;
        p = ProcessFactory::Get() -> CreateProcess("Z0");
        iBeam = 1;
    }

    int nPoint;
    // Read in the data for each experiment
    if(data.is_open()) {
        // First four lines are not needed
        for(int i = 0; i < 4; i++) getline(data,dummy);
        // Read in the fifth line and parse it based on which experiment we are reading in for
        getline(data,dummy);
        if(id < 3) {
            std::vector<std::string> tokens;
            std::istringstream iss(dummy);
            copy(std::istream_iterator<std::string>(iss),
                    std::istream_iterator<std::string>(),
                    back_inserter(tokens));
            ecm = atof(tokens[2].c_str());
            yPz = atof(tokens[3].c_str());
        } else if(id >= 8) {
            std::vector<std::string> tokens;
            std::istringstream iss(dummy);
            copy(std::istream_iterator<std::string>(iss),
                    std::istream_iterator<std::string>(),
                    back_inserter(tokens));
            ecm = atof(tokens[2].c_str());
            xsec = atof(tokens[3].c_str());
        } else {
            std::vector<std::string> tokens;
            std::istringstream iss(dummy);
            copy(std::istream_iterator<std::string>(iss),
                    std::istream_iterator<std::string>(),
                    back_inserter(tokens));
            ecm = atof(tokens[2].c_str());
        }
        // Next line is just a line to label the table, and is not needed here
        getline(data,dummy);
        // Read in each experimental data point until the end of the file is reached
        // The data is parsed, and stored into the proper location for the class
        while(getline(data,dummy)) {
            std::vector<std::string> tokens;
            std::istringstream iss(dummy);
            copy(std::istream_iterator<std::string>(iss),
                    std::istream_iterator<std::string>(),
                    back_inserter(tokens));
            Qmin.push_back(atof(tokens[0].c_str()));
            Qmax.push_back(atof(tokens[1].c_str()));
            pT.push_back(atof(tokens[2].c_str()));
            dataPt.push_back(atof(tokens[3].c_str()));
            statError.push_back(atof(tokens[4].c_str()));
            sysError.push_back(atof(tokens[5].c_str()));
            corrErr.push_back(atof(tokens[7].c_str())/100.0);
            err.push_back(sqrt(pow(statError.back(),2)+pow(sysError.back(),2)));
            yk.push_back(atof(tokens[tokens.size()-1].c_str()));
        }
    } else {
        throw std::runtime_error("Fitting: Invalid experiment: " + name);
    }

    // Ensure that the vector for the theory predicitons is the same size as the number of data points
    theory.resize(dataPt.size());

    SetupProcess(s);
}

void Experiment::SetupProcess(Settings *s) {
    p -> SetScheme(s -> GetSetting<std::string>("Scheme"));
    p -> Initialize(s);
    p -> fitting = true;
    p -> SetProcessType();
    p -> ABSetup();
    p -> SetPDF(pdf);
    p -> SetiBeam(iBeam);
    p -> SetECM(ecm);
    p -> SetFractN(frac_n);
}

void Experiment::CalcChi2() {
    // Function to calculate the Chi^2 of an experiment, including the shifted data from correlated systematic errors
    chi2 = 0;
    CalcShift();
    for(int i = 0; i < theory.size(); i++) {
        chi2 += pow((theory[i]-dataPt[i]+rk*corrErr[i]*dataPt[i])/err[i],2)+rk*rk;        
        //        std::cout << dataPt[i] << "\t" << theory[i] << "\t" << N*theory[i] << "\t" << err[i] << "\t" << pow((N*theory[i]-dataPt[i])/err[i],2) << std::endl;
    }
}

void Experiment::CalcShift() {
    // Funciton to calculate the shift in the data due to systematic errors, from the CTEQ paper (NEEDS TO BE EXTENDED TO MORE THAN ONE VARIABLE!!!)
    A = 1; B = 0;
    for(int i = 0; i < theory.size(); i++) {
        A += corrErr[i]*corrErr[i]*dataPt[i]*dataPt[i]/pow(err[i],2);
        B += corrErr[i]*dataPt[i]*(dataPt[i]-theory[i])/pow(err[i],2);
    }
    rk = B/A;
}

void Experiment::CalcTheory() {
    Hoppet *hoppet = new Hoppet(p);
    // Function to calculate the theory prediction for each experiment, based off the type of experiment
    for(int i = 0; i < dataPt.size(); i++) {
        std::vector<double> dsig, dsigb;
        std::vector<double> SigW, SigA, SigP;
        double SigY;
        std::vector<double> Point(3);
        double dsigAve, err;
        const int Ny = 10;
        const int NQQ = 10;
        if( id == 1 || id == 2) { //E288 and E605 Data Sets
            double DelQQ = Qmax[i]*Qmax[i] - Qmin[i]*Qmin[i];
            double dQQ = DelQQ/(NQQ-1);
            double energy;
            for(int j = 0; j < NQQ; j++) {
                double Q = sqrt(Qmin[i]*Qmin[i]+j*dQQ);
                if(id == 2) {
                    energy = sqrt(pT[i]*pT[i]+Q*Q+yPz*yPz);
                    Point[2] = 0.5*log((energy+yPz)/(energy-yPz));
                } else {
                    Point[2] = yPz;
                }
                Point[0] = Q;
                Point[1] = pT[i];
                SigW = p -> Resum(Point);
                std::map<std::vector<double>,double>::iterator it = yPiece.find(Point);
                if(it == yPiece.end()) {
                    SigA = p -> Asym(Point, hoppet);
                    SigP = p -> Pert(Point);
                    SigY = SigP[0] - SigA[0];
                    yPiece[Point] = SigY;
                } else {
                    SigY = it -> second;
                }
                //                std::cout << Point[0] << "\t" << Point[1] << "\t" << Point[2] << "\t" << SigW[0] << "\t" << SigA[0] << "\t" << SigP[0] << "\t" << SigY << std::endl; 
                dsig.push_back(SigW[0]+SigY*yk[i]);
            }
            dsigAve = smpsna(NQQ,dQQ,dsig,err);
            theory[i] = dsigAve/2.0/M_PI/pT[i];
        } else if(id == 3) { //R209 Data Set
            double ymax = 2.5;
            double ymin = 0.0;
            double DelY = ymax - ymin;
            double dy = DelY/(Ny-1);
            double yrange = Ny;
            double DelQQ = Qmax[i]*Qmax[i]-Qmin[i]*Qmin[i];
            double dQQ = DelQQ/(NQQ-1);
            for(int j = 0; j < NQQ; j++) {
                double Q = sqrt(Qmin[i]*Qmin[i]+j*dQQ);
                dsig.resize(0);
                for(int k = 0; k < Ny; k++) {
                    Point[0] = Q;
                    Point[1] = pT[i];
                    Point[2] = ymin + k*dy;
                    SigW = p -> Resum(Point);
                    std::map<std::vector<double>,double>::iterator it = yPiece.find(Point);
                    if(it == yPiece.end()) {
                        SigA = p -> Asym(Point, hoppet);
                        SigP = p -> Pert(Point);
                        SigY = SigP[0] - SigA[0];
                        yPiece[Point] = SigY;
                    } else {
                        SigY = it -> second;
                    }
                    dsig.push_back(SigW[0]+SigY*yk[i]);
                }
                dsigb.push_back(smpsna(Ny,dy,dsig,err));
            }
            dsigAve = smpsna(NQQ,dQQ,dsigb,err);
            theory[i] = dsigAve/pT[i];
        } else if(id > 3 && id < 8) { //All dsig/dpT data sets
            double Q = Qmin[i];
            double ymax = 4.0;
            double ymin = 0.0;
            double DelY = ymax - ymin;
            double dy = DelY/(Ny-1);
            double yrange = Ny;
            if(pT[i] < 1.5) yk[i] = 0.0;
            for(int k = 0; k < Ny; k++) {
                Point[0] = Q;
                Point[1] = pT[i];
                Point[2] = ymin + k*dy;
                SigW = p -> Resum(Point);
                std::map<std::vector<double>,double>::iterator it = yPiece.find(Point);
                if(it == yPiece.end()) {
                    SigA = p -> Asym(Point, hoppet);
                    SigP = p -> Pert(Point);
                    SigY = SigP[0] - SigA[0];
                    yPiece[Point] = SigY;
                } else {
                    SigY = it -> second;
                }
                dsig.push_back(SigW[0]+SigY*yk[i]);
                //                    std::cout << Point[0] << "\t" << Point[1] << "\t" << Point[2] << "\t" << SigW[0] << "\t" << SigA[0] << "\t" << SigP[0] << "\t" << SigY << std::endl; 
            }
            dsigAve = smpsna(Ny, dy, dsig, err);
            theory[i] = dsigAve*2.0;
        } else if(id > 7) { //All 1/sig dsig/dpT data sets
            double Q = Qmin[i];
            double ymax = 4.0;
            if(id==8) ymax = 2.4;
            double ymin = 0.0;
            double DelY = ymax - ymin;
            double dy = DelY/(Ny-1);
            double yrange = Ny;
            double DelPt;
            if(i!=0) {
                DelPt = pT[i]-pT[i-1];
            } else {
                DelPt = pT[1]-pT[0];
            }
            int Nqt = 10;
            double dPt = DelPt/(Nqt-1);
            //if(pT[i] < 1.5) yk[i] = 0.0;
            for(int j = 0; j < Nqt; j++) {
                dsig.resize(0);
                for(int k = 0; k < Ny; k++) {
                    Point[0] = Q;
                    Point[1] = pT[i]-DelPt/2.0+j*dPt;
                    if(Point[1] == 0) Point[1] = 1E-3;
//                    std::cout << Point[1] << "\t" << pT[i] << "\t" << DelPt/2.0 << std::endl;
                    Point[2] = ymin + k*dy;
                    SigW = p -> Resum(Point);
                    std::map<std::vector<double>,double>::iterator it = yPiece.find(Point);
                    if(it == yPiece.end()) {
                        SigA = p -> Asym(Point,hoppet);
                        SigP = p -> Pert(Point);
                        SigY = SigP[0] - SigA[0];
                        yPiece[Point] = SigY;
                    } else {
                        SigY = it -> second;
                    }
                    dsig.push_back((SigW[0]+SigY)*yk[i]);
                }
                dsigb.push_back(smpsna(Ny,dy,dsig,err));
            }
            dsigAve = smpsna(Nqt, dPt, dsigb, err)/DelPt;
            theory[i] = dsigAve*2.0;
            if(id>7) theory[i] /= xsec*N;
            std::cout << theory[i] << "\t" << dataPt[i] << std::endl;
        }
    }
}

void fcn(int &npar, double *deriv, double &f, double par[], int flag) {
    f = 0;

    for(auto e : experimentList) {
        e -> SetG(par[0],par[1],par[2]);
        e -> SetNorm(par[e -> GetID() + 2]);
    }

    std::vector<std::future<void>> futures;
    for(auto e : experimentList) {
        futures.push_back(std::async(std::launch::async,&Experiment::CalcTheory,e));
    }

    for(int i = 0; i < futures.size(); ++i) {
        futures[i].wait();
    }

    for(auto e: experimentList) {
        e -> CalcChi2();
        f += e -> GetChi2();
        std::cout << e -> GetID() << "\t" << e -> GetChi2() << std::endl;
    }
}

void FitNonPert(const int nparm, std::vector<std::string> expNames, Settings *s, std::vector<double> parms, std::vector<double> step,
        std::vector<double> min, std::vector<double> max, std::vector<std::string> parmName) {
    TMinuit minuit(nparm);
    minuit.SetFCN(fcn);

    double par[nparm];
    double stepSize[nparm];
    double minVal[nparm];
    double maxVal[nparm];
    std::string parName[nparm];

    std::cout << "Initializing data" << std::endl;
    for(auto e : expNames) {
        Experiment *exp = new Experiment(e, s);
        experimentList.push_back(exp);
    }

    std::cout << "Initializing minuit" << std::endl;
    for(int i = 0; i < nparm; i++) {
        par[i] = parms[i];
        stepSize[i] = step[i];
        minVal[i] = min[i];
        maxVal[i] = max[i];
        parName[i] = parmName[i]; 
    }

    for(int i = 0; i < nparm; i++) {
        minuit.DefineParameter(i, parName[i].c_str(),
                par[i], stepSize[i], minVal[i], maxVal[i]);
    }
    minuit.FixParameter(3);
    minuit.FixParameter(4);
    minuit.FixParameter(5);
    minuit.FixParameter(6);
    minuit.FixParameter(7);
    minuit.FixParameter(8);
    minuit.FixParameter(9);
    minuit.FixParameter(11);

    std::cout << "Fitting..." << std::endl;
    do {
        minuit.Migrad();
        std::cout << minuit.GetStatus() << std::endl;
    } while(minuit.GetStatus() == 4); 

    std::cout << "Fitting complete" << std::endl;
    double output[nparm], err[nparm];

    for(int i = 0; i < nparm; i++) {
        minuit.GetParameter(i, output[i], err[i]);
        std::cout << parName[i] << "\t" << output[i] << " +/- " << err[i] << std::endl;
    }

    //    TGraph *g1g2 = (TGraph*) minuit.Contour(100,0,1);
    //    g1g2 -> Draw();
    //    TGraph *g1g3 = (TGraph*) minuit.Contour(100,0,2);
    //    g1g3 -> Draw();
    //    TGraph *g2g3 = (TGraph*) minuit.Contour(100,1,2);
    //    g2g3 -> Draw();

    return;
}

void Experiment::SetG(double g1New, double g2New, double g3New) {
    g1 = g1New; g2 = g2New; g3 = g3New;
    p -> SetG(g1,g2,g3);
}

