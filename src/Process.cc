#include "Process.hh"
#include "Grid.hh"
#include "Error.hh"
#include "Crossing.hh"
#include "Utility.hh"
#include "SudGrid.hh"
#include "TVector3.h"
#include "HoppetInterface.hh"

#include <iomanip>
#include <future>
#include <condition_variable>
#include <mutex>

#define pi M_PI
#define pi2 pi*pi
#define NC 3.0
#define CA NC
#define CF (NC*NC-1)/(2*NC)
#define EULER 0.577215664901
#define ZETA3 1.2020569032
#define B0 (2.0*exp(-EULER))

static std::mutex pdfThreadMutex;
static std::mutex hoppetThreadMutex;

void Process::SetPDFThreaded(Settings *s) {
    std::vector<std::future<void>> futures;
    for(int i = 0; i < nThreads; i++) {
        futures.emplace_back(
                pool -> enqueue([this,s] {
                    std::lock_guard<std::mutex> lock(pdfThreadMutex);
                    PDF *pdfNew = new PDF(s);
                    pdfThreaded[std::this_thread::get_id()] = pdfNew;
                    }));
    }
    for(int i = 0; i < nThreads; i++) {
        futures[i].get();
    }
}

void Process::HoppetStart() {
    hoppet = new Hoppet(this);
}

void Process::SetHoppetThreaded() {
    std::vector<std::future<void>> futures;
    for(int i = 0; i < nThreads; i++) {
        futures.emplace_back(
                pool -> enqueue([this] {
                    std::lock_guard<std::mutex> lock(hoppetThreadMutex);
                    Hoppet *hNew = new Hoppet(this);
                    hoppetThreaded[std::this_thread::get_id()] = hNew;
                    }));
    }
    for(int i = 0; i < nThreads; i++) {
        futures[i].wait();
    }
}

void ProgressBar(double progress) {
    const int barWidth = 100;
    std::cout << "[";
    int pos = barWidth * progress;
    for(int i = 0; i < barWidth; i++) {
        if(i < pos) std::cout << "=";
        else if(i==pos) std::cout << ">";
        else std::cout << " ";
    }
    std::cout << "] " << std::setprecision(2) << std::fixed << double(progress*100.0) << " %\r";
    std::cout.flush();
}

std::vector<double> ReadInput(std::string name) {
    ifstream f(name);
    std::vector<double> result;
    std::string line;
    while(getline(f,line)) result.push_back(atof(line.c_str()));
    f.close();

    return result;
}

bool Process::NeedC2(int lto) {
    if(C==2 && lto == 0) return true;
    else if(AOrder==3 && lto == 2) return true;
    else if(FOrder==2 && lto == 1) return true;
    else return false;
}

void Process::CheckScheme() {
    if(HasJet) {
        throw std::runtime_error("ERROR: CSS not implemented for jet processes!");
    } else if(HasTop) {
        throw std::runtime_error("ERROR: CSS not implemented for top processes!");
    }
}

constexpr double guessFunc(const double Q, const double y) {
    return 8.79837*pow(Q,0.495404)*exp(-0.0491157*pow(fabs(y),1.88376));
}

void Process::TestQt() {
    std::vector<double> pt = {90,4.071,1.2}; 
    std::cout << std::setprecision(6) << std::fixed;
    for(int i = 0; i < 200; i++) {
        pt[0] = 66;
        pt[2] = 0;
        pt[1] = 3.5+i*0.01;
        std::vector<double> resum = Resum(pt);
        pt[2] = 2.4;
        std::vector<double> resum2 = Resum(pt);
        pt[0] = 91;
        pt[2] = 0;
        std::vector<double> resum3 = Resum(pt);
        pt[2] = 2.4;
        std::vector<double> resum4 = Resum(pt);
        pt[0] = 116;
        pt[2] = 0;
        std::vector<double> resum5 = Resum(pt);
        pt[2] = 2.4;
        std::vector<double> resum6 = Resum(pt);
        //std::vector<double> pert = Pert(pt);
        //std::vector<double> asym = Asym(pt,hoppet);
        std::cout << pt[1] << "\t" << resum[0] << "\t" << resum2[0] << "\t" << resum3[0] << "\t" << resum4[0] << "\t" << resum5[0] << "\t" << resum6[0] << std::endl;// << "\t" << pert[0]-asym[0] << "\t" << pert[0] << std::endl;
    }
    //pt[1] = 5;//qtList[i];
    //resum = Resum(pt);
    //pert = Pert(pt);
    //asym = Asym(pt,hoppet);
    //std::cout << 5 /*qtList[i]*/ << "\t" << resum[0] << "\t" << pert[0]-asym[0] << "\t" << pert[0] << std::endl;
    //    std::vector<double> resum = Resum(pt);
    //    std::cout << resum[0] << std::endl;
}

std::vector<double> GetGridVector(std::string filename) {
    std::vector<double> result;
    std::string line;
    ifstream file(filename);

    while(getline(file,line)) result.push_back(atof(line.c_str()));

    return result;
}

std::vector<Grid3D*> Process::GenerateGrid(Settings *s, int lto) {
    std::string qGrid = s -> GetSetting<std::string>("qGrid");
    std::string qtGrid = s -> GetSetting<std::string>("qtGrid");
    std::string yGrid = s -> GetSetting<std::string>("yGrid");

    std::vector<double> qGridVec = GetGridVector(qGrid);
    std::vector<double> qtGridVec = GetGridVector(qtGrid);
    std::vector<double> yGridVec = GetGridVector(yGrid);

    std::vector<Grid3D*> grids;
    int nGrids;
    if(lto == 0)
        nGrids = nModesResum;
    else if(lto == 1)
        nGrids = nModesAsym;
    else if(lto == 2)
        nGrids = nModesAsym;
    else if(lto == 3)
        nGrids = nModesPert;
    else
        throw std::runtime_error("Process: Invalid grid option");

    for(int i = 0; i < nGrids; i++) {
        Grid3D *grid = new Grid3D(qGridVec.size(), yGridVec.size(), qtGridVec.size()); 
        grid -> InitGrid(qGridVec, yGridVec, qtGridVec);
        grids.push_back(grid);
    }

    std::vector<std::future<void>> results;
    for(auto q : qGridVec) {
        for(auto y : yGridVec) {
            results.emplace_back(
                    pool->enqueue([this, grids, nGrids, qtGridVec, lto, q, y] {
                        for(auto qt : qtGridVec) {
                            std::vector<double> point = {q,qt,y};
                            if(lto == 0) {
                                std::vector<double> result = this -> Resum(point);
                                for(int i = 0; i < nGrids; i++) 
                                    grids[i] -> AddPoint(point[0], point[2], point[1], result[i]);
                            } else if(lto == 1) {
                                std::vector<double> result = this -> FixedOrder(point);
                                for(int i = 0; i < nGrids; i++)
                                    grids[i] -> AddPoint(point[0], point[2], point[1], result[i]);
                            } else if(lto == 2) {
                                std::vector<double> result = this -> Asym(point,hoppetThreaded[std::this_thread::get_id()]);
                                for(int i = 0; i < nGrids; i++)
                                    grids[i] -> AddPoint(point[0], point[2], point[1], result[i]);
                            } else if(lto == 3) {
                                std::vector<double> result = this -> Pert(point);
                                for(int i = 0; i < nGrids; i++)
                                    grids[i] -> AddPoint(point[0], point[2], point[1], result[i]);
                            } else {
                                throw std::runtime_error("Process: Invalid grid generation option");
                            }
                        }
                    })
            );
        }
    }

    // WaitAll: wait and process futures in the order they complete
    size_t cur = 0;
    size_t running = results.size();

    while(running > 1) { //poll vector of futures for one that is ready
        std::future<void> &f = results[cur];

        auto status = f.wait_for(std::chrono::milliseconds(10));
        if(status == std::future_status::ready) {
            f.get();

            running--;
            results.erase(results.begin() + cur);
        }

        cur++; if(cur >= running) cur = 0;
        ProgressBar((double)(qGridVec.size()*yGridVec.size()-running)/(double)(qGridVec.size()*yGridVec.size()));
    }

    results[0].get(); //must wait for the last one
    ProgressBar(1);
    std::cout << std::endl;

    return grids;
}

void Process::WriteGrid(Settings *s, std::vector<Grid3D*> grids, int lto) {
    std::string qGrid = s -> GetSetting<std::string>("qGrid");
    std::string qtGrid = s -> GetSetting<std::string>("qtGrid");
    std::string yGrid = s -> GetSetting<std::string>("yGrid");

    std::vector<double> qGridVec = GetGridVector(qGrid);
    std::vector<double> qtGridVec = GetGridVector(qtGrid);
    std::vector<double> yGridVec = GetGridVector(yGrid);

    std::string outFilename = s -> GetSetting<std::string>("gridName");
    ofstream outFile(outFilename);

    WriteHeader(outFile, lto);

    for(auto q : qGridVec) {
        for(auto y : yGridVec) {
            for(auto qt : qtGridVec) {
                outFile << q << "\t" << qt << "\t" << y << "\t";
                for(auto grid : grids)
                    outFile << grid -> FindPoint(q, y, qt) << "\t";
                outFile << std::endl;
            }
        }
    }
}

void Process::WriteHeader(ofstream &outFile, int lto) {
    outFile << " ecm,  ibeam, lto,iproc,iResScheme,fract_n,fCxFCxF,fCxF,fSud, i_pma" << std::endl;
    outFile << GetECM() << "\t" << GetiBeam() << "\t" << lto << "\t" << iProc << "\t" << 1 << "\t" << fractN << "\t0\t0\t0\t1" << std::endl;
    outFile << "ISET,INONPERT,IFLAG_C3,C1,C2,C3,C4,KinCorr" << std::endl;
    outFile << 11900 << "\t" << iNonPert << "\t" << iCFlags << "\t" << C1 << "\t" << C2 << "\n" << C3 << "\t" << C4 << "\t" << kinCorr << std::endl;
    outFile << "MT,MW,MZ,MH,MA" << std::endl;
    outFile << mt << "\t" << mw << "\t" << mz << "\n" << mh << "\t" << 0.000 << std::endl;
    outFile << "  TYPE_V:   " << ProcessName << std::endl;
    outFile << "bmax,g1,g2,g3,Q0in:\t" << bMax << "\t" << g[0] << "\t" << g[1] << "\t" << g[2] << "\t" << Q0 << std::endl;
    outFile << " Mass of V,h1,A1,A2,A3,B1,B2,Nf,norder,n_sud_a,n_sud_b,n_wil_c,i_fsr,R" << std::endl;
    outFile << mB << "\t" << B0 << "\t" << A1Coeff << "\n" << A2Coeff[2] << "\t" << B1Coeff[2] << "\t" << B2Coeff[2] << std::endl;
    outFile << 5 << "\t" << A << "\t" << B << "\t" << C << "\t" << FSR << "\t" << R << std::endl;
    outFile << "  Q,qT,y, CSS L0, CSS A3, ASY L0, ASY A3" << std::endl;
}

void Process::ReadGrid(Settings *s, int lto) {
    std::string inFilename = s -> GetSetting<std::string>("gridName");
    ifstream inFile(inFilename);
    if(!inFile.is_open()) throw std::runtime_error("Process: " + inFilename + " does not exist");
    CheckHeader(inFile, s);
    std::vector<int> gridInfo = CheckSum(inFile, inFilename);
    gridInfo.push_back(lto);
    gridMatched = ReadIn(inFile, gridInfo);
}

std::vector<int> Process::CheckSum(ifstream &inFile, std::string filename) {
    std::cout << "Checking consistency of " <<  filename << std::endl;

    int headerLength =  15;
    int nColumns = GetNColumns(inFile, headerLength);
    int fileLength =  GetFileLength(inFile, headerLength);
    int fileLengthTot = fileLength;

    std::cout << nColumns << "\t" << fileLength << std::endl;

    // Determine number of Q points
    int nQ = Sample(inFile, headerLength, nColumns, fileLength, 1);

    // Determine number of y points
    fileLength /= nQ;
    int nY = Sample(inFile, headerLength, nColumns, fileLength, 3);

    // Determine number of qT points 
    fileLength /= nY;
    int nQT = Sample(inFile, headerLength, nColumns, fileLength, 2);

    // Check to ensure that the number of grid points is consistent with the filelength
    if(fileLengthTot == nQ*nY*nQT) {
        std::cout << "File checksum: OK" << std::endl;
        std::vector<int> gridSize = {nQ, nY, nQT, nColumns, headerLength};
        return gridSize;
    } else throw std::runtime_error("Grid: File checksum is BAD. The grid file is corrupt");
}

int Process::GetNColumns(ifstream &inFile, int headerLength) {
    double A[20];
    std::string line;

    inFile.clear();
    inFile.seekg(std::ios::beg);
    for(int i = 0; i < headerLength; i++) {
        std::getline(inFile,line);
    }

    inFile >> line;
    A[0] = std::atof(line.c_str());
    for(int i=1; i < 20; i++) {
        inFile >> line;
        A[i] = std::atof(line.c_str());
        if(A[i] == A[0]) {
            inFile.clear();
            inFile.seekg(0, std::ios::beg);
            return i;
        }
    }
    throw std::runtime_error("Grid: Cannot find the length of the column, ensure the grid file is not corrupt");
}

int Process::GetFileLength(ifstream &inFile, int headerLength) {
    std::string line;
    int length = 0;

    for(int i = 0; i < headerLength; i++) std::getline(inFile,line);
    while(std::getline(inFile,line)) {
        ++length;
    }

    inFile.clear();
    inFile.seekg(0, std::ios::beg);

    return length;
}

int Process::Sample(ifstream &inFile, int headerLength, int nColumns, int length, int mode) {
    double A[nColumns], D=-100.0, Q;
    int number = 0;

    std::string line;

    // Skip over header
    inFile.clear();
    inFile.seekg(0, std::ios::beg);
    for(int i = 0; i < headerLength; i++) std::getline(inFile, line);

    for(int i = 0; i < length; i++) {
        for(int j = 0; j < nColumns; j++) {
            inFile >> line;
            A[j] = std::atof(line.c_str());
            Q = A[0];
        }
        if(A[mode-1] > D) {
            D = A[mode-1];
            number++;
        }
    }
    if(mode == 3) {
        for(int j = 0; j < nColumns; j++) {
            inFile >> line;
            A[j] = std::atof(line.c_str());
            if(A[0] == Q) throw std::runtime_error("Grid: File checksum is BAD. Grid is corrupt.");
        }
    }
    return number;
}

std::vector<Grid3D*> Process::ReadIn(ifstream &inFile, std::vector<int> gridInfo) {
    // Skip over header
    inFile.clear();
    inFile.seekg(0, std::ios::beg);
    std::string line;
    for(int i = 0; i < gridInfo[4]; i++) std::getline(inFile, line);

    std::vector<Grid3D*> grids;
    int lto = gridInfo[5];
    if(lto == 0) grids.resize(nModesResum);
    else if(lto == 1 || lto == 2) grids.resize(nModesAsym);
    else if(lto == 3) grids.resize(nModesPert);
    else if(lto == 6) grids.resize(nModesResum);
    else throw std::runtime_error("Process: Invalid grid request");

    for(int i = 0; i < grids.size(); i++) grids[i] = new Grid3D(gridInfo[0], gridInfo[1], gridInfo[2]);

    std::cout << "Reading in grid...";
    std::cout << std::flush;

    double Q_V = -10.0;
    int iq = -1;
    double A[gridInfo[3]];

    std::vector<double> Q(gridInfo[0]), y(gridInfo[1]), qT(gridInfo[2]);
    for(unsigned int i = 0; i < Q.size(); i++) {
        for(unsigned int j = 0; j < y.size(); j++) {
            for(unsigned int k = 0; k < qT.size(); k++) {
                for(int n = 0; n < gridInfo[3]; n++) {
                    inFile >> A[n];
                }
                Q[i] = A[0];
                y[j] = A[2];
                qT[k] = A[1];
                for(int m = 0; m < grids.size(); m++) 
                    grids[m] -> AddPoint(i,j,k,A[3+m]);
            }
        }
    }

    for(auto grid : grids) {
        grid -> InitGrid(Q,y,qT);
    }

    std::cout << "done" << std::endl;

    return grids;
}

void Process::CheckHeader(ifstream &inFile, Settings *s) {
    std::string line;
    std::getline(inFile, line);
    double ecmIn, fractNIn, C1In, C2In, C3In, C4In, mtIn, mwIn, mzIn, mhIn, maIn, bMaxIn, Q0In, RIn;
    int iBeamIn, ltoIn, iProcIn, iSetIn, iNonPertIn, iCFlagsIn, kinCorrIn, AIn, BIn, CIn, FSRIn, schemeIn;
    int fCxFCxFIn, fCxFIn, fIPMAIn, nfMaxIn;
    std::string ProcessNameIn;
    std::vector<double> gIn(3);
    inFile >> ecmIn >> iBeamIn >> ltoIn >> iProcIn >> schemeIn >> fractNIn >> fCxFCxFIn >> fCxFIn >> fIPMAIn;
    if(GetECM() != ecmIn) throw std::runtime_error("Process: Grid file being read in does not match resbos.config file ECM value");
    if(GetiBeam() != iBeamIn) throw std::runtime_error("Process: Grid file being read in does not match resbos.config file iBeam value");
    if(iProcIn != iProc) throw std::runtime_error("Process: Grid file being read in does not match resbos.config file iProc value");
    if(fractNIn != fractN) throw std::runtime_error("Process: Grid file being read in does not match resbos.config file fractN value");
    std::getline(inFile, line);
    std::getline(inFile, line);
    inFile >> iSetIn >> iNonPertIn >> iCFlagsIn >> C1In >> C2In >> C3In >> C4In >> kinCorrIn;
    if(iNonPertIn != iNonPert) throw std::runtime_error("Process: Grid file being read in does not match resbos.config file iNonPert value");
    if(iCFlagsIn != iCFlags) throw std::runtime_error("Process: Grid file being read in does not match resbos.config file iCFlags value");
    if(kinCorrIn != kinCorr) throw std::runtime_error("Process: Grid file being read in does not match resbos.config file kinCorr value");
    std::getline(inFile,line);
    std::getline(inFile,line);
    inFile >> mtIn >> mwIn >> mzIn >> mhIn >> maIn;
    if(mtIn != mt) std::cerr << "Warning: Process: Grid file mt does not match resbos.config, using that from resbos.config" << std::endl;
    if(mwIn != mw) std::cerr << "Warning: Process: Grid file mw does not match resbos.config, using that from resbos.config" << std::endl;
    if(mzIn != mz) std::cerr << "Warning: Process: Grid file mz does not match resbos.config, using that from resbos.config" << std::endl;
    if(mhIn != mh) std::cerr << "Warning: Process: Grid file mh does not match resbos.config, using that from resbos.config" << std::endl;
    std::getline(inFile,line);
    std::getline(inFile, line); // Need to deal with process name
    std::getline(inFile, line); // Need to deal with non-pert parameters 
    std::getline(inFile, line);
    std::getline(inFile, line); // This line is not needed, since it gets checked by other checks 
    inFile >> nfMaxIn >> AIn >> BIn >> CIn >> FSRIn >> RIn;
    // These only need to be checked for lto = 0 (resummed calculation, the others are determined by the order which is currently not stored in the grid
    if(ltoIn == 0){
        if(AIn != A) throw std::runtime_error("Process: Grid file being read in does not match resbos.config file AOrder value");
        if(BIn != B) throw std::runtime_error("Process: Grid file being read in does not match resbos.config file BOrder value");
        if(CIn != C) throw std::runtime_error("Process: Grid file being read in does not match resbos.config file COrder value");
    }
    // These two are process dependent and should only be checked if using a process that cares about these values
    //    if(FSRIn != FSR) throw std::runtime_error("Process: Grid file being read in does not match resbos.config file FSR value");
    //    if(RIn != R) throw std::runtime_error("Process: Grid file being read in does not match resbos.config file R value");

    // Read last line at the end to ensure grid readin starts at the correct line 
    std::getline(inFile, line);
    std::getline(inFile, line);
}

void Process::Initialize(Settings *s){
    SetProcess(s->GetSetting<std::string>("process")); 
    SetPDFInfo(s->GetSetting<std::string>("pdf")); 
    SetPDFNum(s->GetSetting<int>("iset"));
    if(s->GetSetting<std::string>("Xsec") == "total") incY = true;
    else incY = false;

    beam = s->GetSetting<int>("beam");
    kinCorr = s->GetSetting<int>("kinCorr");
    A = s -> GetSetting<int>("AOrder");
    B = s -> GetSetting<int>("BOrder");
    C = s -> GetSetting<int>("COrder");
    HOrder = s -> GetSetting<int>("HOrder");
    FOrder = s -> GetSetting<int>("FOrder");
    AOrder = s -> GetSetting<int>("AsymOrder");
    FSR = s -> GetSetting<int>("FSR");
    iNonPert = s -> GetSetting<int>("iNonPert");
    iCFlags = s -> GetSetting<int>("CFlags");
    iProc = s -> GetSetting<int>("iProc");
    ngag = s -> GetSetting<int>("ngag");
    fractN = s -> GetSetting<double>("fractN");
    ECM = s -> GetSetting<double>("ECM");
    R = s -> GetSetting<double>("R");
    bMax = s -> GetSetting<double>("bMax");
    std::string gees = s -> GetSetting<std::string>("g");
    std::stringstream ss(gees);
    double i;
    while( ss >> i) {
        g.push_back(i);
        if(ss.peek() == ',' || ss.peek() == ' ') ss.ignore();
    }

    Q0 = s -> GetSetting<double>("Q0");
    md = s -> GetSetting<double>("md");
    mu = s -> GetSetting<double>("mu");
    ms = s -> GetSetting<double>("ms");
    mc = s -> GetSetting<double>("mc");
    mb = s -> GetSetting<double>("mb");
    mw = s -> GetSetting<double>("MW");
    mz = s -> GetSetting<double>("MZ");
    mt = s -> GetSetting<double>("MT");

    Qmin = s -> GetSetting<double>("qMin");
    Qmax = s -> GetSetting<double>("qMax");
    yMax = s -> GetSetting<double>("yMax");

    double r2 = sqrt(2);

    SetNDim();
    ps.SetECM(ECM);
    ps.SetNPrimaryPart(2);
    ps.SetIMonte(2);
    ps.SetIQt(0);
    std::vector<double> Mass = {mz,0,0};
    ps.SetMass(Mass);
    ps.SetQRange(s -> GetSetting<double>("Qmin"), s -> GetSetting<double>("Qmax"));
    ps.SetQtRange(s -> GetSetting<double>("Qtmin"), s -> GetSetting<double>("Qtmax"));

    mw2=pow(mw,2);
    mz2=pow(mz,2);

    ewDelA=0.0591+40.0/9.0*ewAlpha/pi*log(mz/91.187);

    ewAMZ=ewAlpha/(1.0-ewDelA);
    ewA=pi*ewAlpha/r2/gmu;

    //    double alpiMT =  alpi(mt);

    ewDelRho = 3.0*gmu*pow(mt,2)/8/r2/pi2;
    //    ewDelRho *= (1-2.0/3.0*(pi2/3+1)*alpiMT);
    ewRho = 1.0/(1.0-ewDelRho);

    //On-shell scheme
    sw2 = 1.0-mw2/mz2;
    sw = sqrt(sw2);
    cw2 = 1-sw2;
    cw = sqrt(cw2);

    //Calculate delta_r using Mw
    A02 = pi*ewAMZ/r2/gmu;
    ewDelR = 1 - A02/mw2/sw2;

    ewDelKA = ewDelA - ewDelR;

    sw2EffMz = 0.23143;
    sw2Eff = sw2EffMz;

    swEff = sqrt(sw2Eff);
    cwEff = sqrt(1-sw2Eff);
    twEff = swEff/cwEff;

    aem = r2*mw2*gmu*sw2/pi;
    aemEZ=1.0/128.937;
    alphaEmMz = ewAMZ;
    gWeak2 = aem*4*pi/sw2;
    gWeak = sqrt(gWeak2);
    gFermi = pi*aem/r2/sw2/mw2;

    // L/R Quark Couplings
    QU = 2.0/3.0;
    QD = -1.0/3.0;
    XLU = 1.0-2.0*sw2Eff*QU;
    XLD = -1.0-2.0*sw2Eff*QD;
    XRU = -2.0*QU*sw2Eff;
    XRD = -2.0*QD*sw2Eff;

    QE = -1.0;
    XLE = -1.0-2.0*sw2Eff*QE;
    XRE = -2.0*QE*sw2Eff;

    wCoupl = r2*mw2*gmu/2.0;
    zCoupl = pi*alphaEmMz/sw2/cw2;
    aCoupl = r2*mw2*gmu*2*sw2;
    hCoupl = r2*gmu*pi/576;

    gamW = gFermi*pow(mw,3)/6/pi/r2*9;
    gamW2 = gamW*gamW;

    gamZNLO = 2.4842748929110021;

    SetC1C4();
}

void Process::InitSudGrid() {
    // Initialize the Grid2D objects
    std::vector<double> xVec, qVec;
    for(int i = 0; i < nX; i++) {
        double xMin = 66;
        double xMax = 116;
        double mz = 91.18;
        double x = (double)i/(double)nX;
        double yMinQ = (pow(xMin,2)-mz*mz)/(mz*2.5);
        double yMaxQ = (pow(xMax,2)-mz*mz)/(mz*2.5);
        double yVar = atan(yMaxQ)*x+(1-x)*atan(yMinQ);
        double yNorm = atan(yMaxQ)-atan(yMinQ);
        double Q2 = mz*mz+mz*2.5*tan(yVar);
        xVec.push_back(sqrt(Q2));
    }
    for(int j = 0; j < nB; j++) {
        double dtt = 1.5/(double)nB;
        double qBase = 0.1;
        double tt = 1.0+j*dtt;
        double b = C2/(qBase*exp(exp(tt)));;
        qVec.push_back(b);
    }
    sudGrid = new Grid2D(nB, nX);
    sudGrid -> InitGrid(qVec,xVec);
    for(unsigned int i = 0; i < nX; i++) {
        for(unsigned int j = 0; j < nB; j++) {
            sudGrid -> AddPoint(j,i,Sudakov(qVec[j],xVec[i]));
        }
    }
}

void Process::InitCxFGrid() {
    std::cout << "Initializing CxFGrid for set: " << set << std::endl;
    // Initialize the Grid2D objects
    std::vector<double> xVec, qVec;
    for(int i = 0; i < nX; i++) {
        double A = 3.0;
        double xMin = 1E-8;
        double zMin = pow(xMin,1/A);
        double dz = (1-zMin)/nX;
        double z = zMin + i*dz;
        xVec.push_back(pow(z,A));
    }
    for(int j = 0; j < nB; j++) {
        double dtt = 1.5/(double)nB;
        double qBase = 0.1;
        double tt = 1.0+j*dtt;
        qVec.push_back(qBase*exp(exp(tt)));
    }
    cxfGrid.resize(11);
    for(int i = 1; i < 6; i++) {
        cxfGrid[i] = new Grid2D(nX,nB);
        cxfGrid[i] -> InitGrid(xVec,qVec);
        cxfGrid[i+5] = new Grid2D(nX,nB);
        cxfGrid[i+5] -> InitGrid(xVec,qVec);
    }

    // Generate grids
    std::vector<std::future<void>> futures;
    progress = 0;
    for(int k = 1; k <= 5; k++) {
        for(int iX = 0; iX < nX; iX++) {
            futures.emplace_back(
                    pool->enqueue([this, k, iX] {
                        ParallelCxFGrid(k, iX, cxfGrid[k], cxfGrid[k+5], pdfThreaded[std::this_thread::get_id()], hoppetThreaded[std::this_thread::get_id()]);
//                        ProgressBar((double)progress/(double)(5*(nX-1)*nB));
                    })
            );
        }
    }

    // WaitAll: wait and process futures in the order they complete
    size_t cur = 0;
    size_t running = futures.size();

    while(running > 1) { //poll vector of futures for one that is ready
        std::future<void> &f = futures[cur];

        auto status = f.wait_for(std::chrono::milliseconds(10));
        if(status == std::future_status::ready) {
            f.get();

            running--;
            futures.erase(futures.begin() + cur);
        }

        cur++; if(cur >= running) cur = 0;
        ProgressBar((double)progress/(double)(5*(nX)*nB));
    }

    futures[0].get(); //must wait for the last one
    ProgressBar(1);
    std::cout << std::endl;

    std::cout << std::setprecision(6) << std::scientific;

    double x = 0.01, b = 0.03733056573857667;
    double bs = bStar(b);
    double mu = C3/bs;
    std::cout << C3 << "\t" << B0 << "\t" << 1.0/B0 << "\t" <<  mu << "\t" << pdf->Alpi(mu) << std::endl;
    int nf = pdf -> NFL(mu);
    for(int i = 1; i < 6; i++) {
        std::cout << i << "\t" << cxfGrid[i] -> Interpolate(x,mu)/x << "\t" << SearchCxFMap(i,x,mu,nf) << std::endl;
        std::cout << -i << "\t" << cxfGrid[i+5] -> Interpolate(x,mu)/x << "\t" << SearchCxFMap(-i,x,mu,nf) << std::endl;
    }
    x = 0.000083;
    b = 0.4;
    bs = bStar(b);
    mu = C3/bs;
    nf = pdf -> NFL(mu);
    std::cout << mu << "\t" << mb << std::endl;
    for(int i = 1; i <= nf; i++) {
        std::cout << i << "\t" << cxfGrid[i] -> Interpolate(x,mu)/x << "\t" << SearchCxFMap(i,x,mu,nf) << std::endl;
        std::cout << -i << "\t" << cxfGrid[i+5] -> Interpolate(x,mu)/x << "\t" << SearchCxFMap(-i,x,mu,nf) << std::endl;
    }
    x = 0.675128;
    for(int i = 1; i <= nf; i++) {
        std::cout << i << "\t" << cxfGrid[i] -> Interpolate(x,mu)/x << "\t" << SearchCxFMap(i,x,mu,nf) << std::endl;
        std::cout << -i << "\t" << cxfGrid[i+5] -> Interpolate(x,mu)/x << "\t" << SearchCxFMap(-i,x,mu,nf) << std::endl;
    }

    std::string CxfCxfGridFile = "CxfGrids/CGrid_";
    CxfCxfGridFile += Convert::TtoString(iCFlags);
    CxfCxfGridFile += "_";
    CxfCxfGridFile += Convert::TtoString(set);
    CxfCxfGridFile += ".txt";
    ofstream output(CxfCxfGridFile);
    for(unsigned int i = 0; i < nX; i++) {
        for(unsigned int j = 0; j < nB; j++) {
            output << cxfGrid[1] -> GetX(i) << "  " << cxfGrid[1] -> GetY(j) << "  ";
            for(int k = 1; k < 11; k++) {
                output << cxfGrid[k] -> FindPoint(i,j) << "  ";
            }
            output << std::endl;
        }
    }
}
        
void Process::SwitchSet(int i) {
    set = i; 
    hoppet -> SwitchSet(this,i);
}

void Process::LoadCxF(std::string filename) {
    ifstream input(filename);
    if(!input.is_open()) throw std::runtime_error("LoadCxF: File does not exist!");
    std::vector<double> xVec, qVec;
    for(int i = 0; i < nX; i++) {
        double A = 3.0;
        double xMin = 1E-8;
        double zMin = pow(xMin,1/A);
        double dz = (1-zMin)/nX;
        double z = zMin + i*dz;
        xVec.push_back(pow(z,A));
    }
    for(int j = 0; j < nB; j++) {
        double dtt = 1.5/(double)nB;
        double qBase = 0.1;
        double tt = 1.0+j*dtt;
        qVec.push_back(qBase*exp(exp(tt)));
    }
    cxfGrid.resize(11);
    for(int i = 1; i < 6; i++) {
        cxfGrid[i] = new Grid2D(nX,nB);
        cxfGrid[i] -> InitGrid(xVec,qVec);
        cxfGrid[i+5] = new Grid2D(nX,nB);
        cxfGrid[i+5] -> InitGrid(xVec,qVec);
    }

    double x, amu, u, d, c, s, b, ub, db, cb, sb, bb;
    std::string dummy;
    for(unsigned int i = 0; i < nX; i++) {
        for(unsigned int j = 0; j < nB; j++) {
            input >> x >> amu >> d >> u >> s >> c >> b >> db >> ub >> sb >> cb >> bb;
            std::getline(input,dummy);
            cxfGrid[1]  -> AddPoint(i,j,d);
            cxfGrid[2]  -> AddPoint(i,j,u);
            cxfGrid[3]  -> AddPoint(i,j,s);
            cxfGrid[4]  -> AddPoint(i,j,c);
            cxfGrid[5]  -> AddPoint(i,j,b);
            cxfGrid[6]  -> AddPoint(i,j,db);
            cxfGrid[7]  -> AddPoint(i,j,ub);
            cxfGrid[8]  -> AddPoint(i,j,sb);
            cxfGrid[9]  -> AddPoint(i,j,cb);
            cxfGrid[10] -> AddPoint(i,j,bb);
        }
    }
    input.close();
    return;
}

void Process::LoadC2xF(std::string filename) {
    ifstream input(filename);
    if(!input.is_open()) throw std::runtime_error("LoadC2xF: File does not exist!");
    std::vector<double> xVec, qVec;
    for(int i = 0; i < nX; i++) {
        double A = 3.0;
        double xMin = 1E-8;
        double zMin = pow(xMin,1/A);
        double dz = (1-zMin)/nX;
        double z = zMin + i*dz;
        xVec.push_back(pow(z,A));
    }
    for(int j = 0; j < nB; j++) {
        double dtt = 1.5/(double)nB;
        double qBase = 0.1;
        double tt = 1.0+j*dtt;
        qVec.push_back(qBase*exp(exp(tt)));
    }
    c2xfGrid.resize(11);
    for(int i = 1; i < 6; i++) {
        c2xfGrid[i] = new Grid2D(nX,nB);
        c2xfGrid[i] -> InitGrid(xVec,qVec);
        c2xfGrid[i+5] = new Grid2D(nX,nB);
        c2xfGrid[i+5] -> InitGrid(xVec,qVec);
    }

    double x, amu, u, d, c, s, b, ub, db, cb, sb, bb;
    std::string dummy;
    for(unsigned int i = 0; i < nX; i++) {
        for(unsigned int j = 0; j < nB; j++) {
            input >> x >> amu >> d >> u >> s >> c >> b >> db >> ub >> sb >> cb >> bb;
            std::getline(input,dummy);
            c2xfGrid[1]  -> AddPoint(i,j,d);
            c2xfGrid[2]  -> AddPoint(i,j,u);
            c2xfGrid[3]  -> AddPoint(i,j,s);
            c2xfGrid[4]  -> AddPoint(i,j,c);
            c2xfGrid[5]  -> AddPoint(i,j,b);
            c2xfGrid[6]  -> AddPoint(i,j,db);
            c2xfGrid[7]  -> AddPoint(i,j,ub);
            c2xfGrid[8]  -> AddPoint(i,j,sb);
            c2xfGrid[9]  -> AddPoint(i,j,cb);
            c2xfGrid[10] -> AddPoint(i,j,bb);
        }
    }
    input.close();
    return;
}

void Process::LoadC2xP1xF(std::string filename) {
    ifstream input(filename);
    if(!input.is_open()) throw std::runtime_error("LoadC2xP1xF: File does not exist!");
    std::vector<double> xVec, qVec;
    for(int i = 0; i < nX; i++) {
        double A = 3.0;
        double xMin = 1E-8;
        double zMin = pow(xMin,1/A);
        double dz = (1-zMin)/nX;
        double z = zMin + i*dz;
        xVec.push_back(pow(z,A));
    }
    for(int j = 0; j < nB; j++) {
        double dtt = 1.5/(double)nB;
        double qBase = 0.1;
        double tt = 1.0+j*dtt;
        qVec.push_back(qBase*exp(exp(tt)));
    }
    c2xP1xfGrid.resize(11);
    for(int i = 1; i < 6; i++) {
        c2xP1xfGrid[i] = new Grid2D(nX,nB);
        c2xP1xfGrid[i] -> InitGrid(xVec,qVec);
        c2xP1xfGrid[i+5] = new Grid2D(nX,nB);
        c2xP1xfGrid[i+5] -> InitGrid(xVec,qVec);
    }

    double x, amu, u, d, c, s, b, ub, db, cb, sb, bb;
    std::string dummy;
    for(unsigned int i = 0; i < nX; i++) {
        for(unsigned int j = 0; j < nB; j++) {
            input >> x >> amu >> d >> u >> s >> c >> b >> db >> ub >> sb >> cb >> bb;
            std::getline(input,dummy);
            c2xP1xfGrid[1]  -> AddPoint(i,j,d);
            c2xP1xfGrid[2]  -> AddPoint(i,j,u);
            c2xP1xfGrid[3]  -> AddPoint(i,j,s);
            c2xP1xfGrid[4]  -> AddPoint(i,j,c);
            c2xP1xfGrid[5]  -> AddPoint(i,j,b);
            c2xP1xfGrid[6]  -> AddPoint(i,j,db);
            c2xP1xfGrid[7]  -> AddPoint(i,j,ub);
            c2xP1xfGrid[8]  -> AddPoint(i,j,sb);
            c2xP1xfGrid[9]  -> AddPoint(i,j,cb);
            c2xP1xfGrid[10] -> AddPoint(i,j,bb);
        }
    }
    input.close();
    return;
}

void Process::LoadC1xF(std::string filename) {
    ifstream input(filename);
    if(!input.is_open()) throw std::runtime_error("LoadC1xF: File does not exist!");
    std::vector<double> xVec, qVec;
    for(int i = 0; i < nX; i++) {
        double A = 3.0;
        double xMin = 1E-8;
        double zMin = pow(xMin,1/A);
        double dz = (1-zMin)/nX;
        double z = zMin + i*dz;
        xVec.push_back(pow(z,A));
    }
    for(int j = 0; j < nB; j++) {
        double dtt = 1.5/(double)nB;
        double qBase = 0.1;
        double tt = 1.0+j*dtt;
        qVec.push_back(qBase*exp(exp(tt)));
    }
    c1xfGrid.resize(11);
    for(int i = 1; i < 6; i++) {
        c1xfGrid[i] = new Grid2D(nX,nB);
        c1xfGrid[i] -> InitGrid(xVec,qVec);
        c1xfGrid[i+5] = new Grid2D(nX,nB);
        c1xfGrid[i+5] -> InitGrid(xVec,qVec);
    }

    double x, amu, u, d, c, s, b, ub, db, cb, sb, bb;
    std::string dummy;
    for(unsigned int i = 0; i < nX; i++) {
        for(unsigned int j = 0; j < nB; j++) {
            input >> x >> amu >> d >> u >> s >> c >> b >> db >> ub >> sb >> cb >> bb;
            std::getline(input,dummy);
            c1xfGrid[1]  -> AddPoint(i,j,d);
            c1xfGrid[2]  -> AddPoint(i,j,u);
            c1xfGrid[3]  -> AddPoint(i,j,s);
            c1xfGrid[4]  -> AddPoint(i,j,c);
            c1xfGrid[5]  -> AddPoint(i,j,b);
            c1xfGrid[6]  -> AddPoint(i,j,db);
            c1xfGrid[7]  -> AddPoint(i,j,ub);
            c1xfGrid[8]  -> AddPoint(i,j,sb);
            c1xfGrid[9]  -> AddPoint(i,j,cb);
            c1xfGrid[10] -> AddPoint(i,j,bb);
        }
    }
    input.close();
    return;
}

void Process::LoadC1xP1xF(std::string filename) {
    ifstream input(filename);
    if(!input.is_open()) throw std::runtime_error("LoadC1xP1xF: File does not exist!");
    std::vector<double> xVec, qVec;
    for(int i = 0; i < nX; i++) {
        double A = 3.0;
        double xMin = 1E-8;
        double zMin = pow(xMin,1/A);
        double dz = (1-zMin)/nX;
        double z = zMin + i*dz;
        xVec.push_back(pow(z,A));
    }
    for(int j = 0; j < nB; j++) {
        double dtt = 1.5/(double)nB;
        double qBase = 0.1;
        double tt = 1.0+j*dtt;
        qVec.push_back(qBase*exp(exp(tt)));
    }
    c1xP1xfGrid.resize(11);
    for(int i = 1; i < 6; i++) {
        c1xP1xfGrid[i] = new Grid2D(nX,nB);
        c1xP1xfGrid[i] -> InitGrid(xVec,qVec);
        c1xP1xfGrid[i+5] = new Grid2D(nX,nB);
        c1xP1xfGrid[i+5] -> InitGrid(xVec,qVec);
    }

    double x, amu, u, d, c, s, b, ub, db, cb, sb, bb;
    std::string dummy;
    for(unsigned int i = 0; i < nX; i++) {
        for(unsigned int j = 0; j < nB; j++) {
            input >> x >> amu >> d >> u >> s >> c >> b >> db >> ub >> sb >> cb >> bb;
            std::getline(input,dummy);
            c1xP1xfGrid[1]  -> AddPoint(i,j,d);
            c1xP1xfGrid[2]  -> AddPoint(i,j,u);
            c1xP1xfGrid[3]  -> AddPoint(i,j,s);
            c1xP1xfGrid[4]  -> AddPoint(i,j,c);
            c1xP1xfGrid[5]  -> AddPoint(i,j,b);
            c1xP1xfGrid[6]  -> AddPoint(i,j,db);
            c1xP1xfGrid[7]  -> AddPoint(i,j,ub);
            c1xP1xfGrid[8]  -> AddPoint(i,j,sb);
            c1xP1xfGrid[9]  -> AddPoint(i,j,cb);
            c1xP1xfGrid[10] -> AddPoint(i,j,bb);
        }
    }
    input.close();
    return;
}

void Process::LoadC1xP2xF(std::string filename) {
    ifstream input(filename);
    if(!input.is_open()) throw std::runtime_error("LoadC1xP2xF: File does not exist!");
    std::vector<double> xVec, qVec;
    for(int i = 0; i < nX; i++) {
        double A = 3.0;
        double xMin = 1E-8;
        double zMin = pow(xMin,1/A);
        double dz = (1-zMin)/nX;
        double z = zMin + i*dz;
        xVec.push_back(pow(z,A));
    }
    for(int j = 0; j < nB; j++) {
        double dtt = 1.5/(double)nB;
        double qBase = 0.1;
        double tt = 1.0+j*dtt;
        qVec.push_back(qBase*exp(exp(tt)));
    }
    c1xP2xfGrid.resize(11);
    for(int i = 1; i < 6; i++) {
        c1xP2xfGrid[i] = new Grid2D(nX,nB);
        c1xP2xfGrid[i] -> InitGrid(xVec,qVec);
        c1xP2xfGrid[i+5] = new Grid2D(nX,nB);
        c1xP2xfGrid[i+5] -> InitGrid(xVec,qVec);
    }

    double x, amu, u, d, c, s, b, ub, db, cb, sb, bb;
    std::string dummy;
    for(unsigned int i = 0; i < nX; i++) {
        for(unsigned int j = 0; j < nB; j++) {
            input >> x >> amu >> d >> u >> s >> c >> b >> db >> ub >> sb >> cb >> bb;
            std::getline(input,dummy);
            c1xP2xfGrid[1]  -> AddPoint(i,j,d);
            c1xP2xfGrid[2]  -> AddPoint(i,j,u);
            c1xP2xfGrid[3]  -> AddPoint(i,j,s);
            c1xP2xfGrid[4]  -> AddPoint(i,j,c);
            c1xP2xfGrid[5]  -> AddPoint(i,j,b);
            c1xP2xfGrid[6]  -> AddPoint(i,j,db);
            c1xP2xfGrid[7]  -> AddPoint(i,j,ub);
            c1xP2xfGrid[8]  -> AddPoint(i,j,sb);
            c1xP2xfGrid[9]  -> AddPoint(i,j,cb);
            c1xP2xfGrid[10] -> AddPoint(i,j,bb);
        }
    }
    input.close();
    return;
}

void Process::LoadC1xP1xP1xF(std::string filename) {
    ifstream input(filename);
    if(!input.is_open()) throw std::runtime_error("LoadC1xP1xP1xF: File does not exist!");
    std::vector<double> xVec, qVec;
    for(int i = 0; i < nX; i++) {
        double A = 3.0;
        double xMin = 1E-8;
        double zMin = pow(xMin,1/A);
        double dz = (1-zMin)/nX;
        double z = zMin + i*dz;
        xVec.push_back(pow(z,A));
    }
    for(int j = 0; j < nB; j++) {
        double dtt = 1.5/(double)nB;
        double qBase = 0.1;
        double tt = 1.0+j*dtt;
        qVec.push_back(qBase*exp(exp(tt)));
    }
    c1xP1xP1xfGrid.resize(11);
    for(int i = 1; i < 6; i++) {
        c1xP1xP1xfGrid[i] = new Grid2D(nX,nB);
        c1xP1xP1xfGrid[i] -> InitGrid(xVec,qVec);
        c1xP1xP1xfGrid[i+5] = new Grid2D(nX,nB);
        c1xP1xP1xfGrid[i+5] -> InitGrid(xVec,qVec);
    }

    double x, amu, u, d, c, s, b, ub, db, cb, sb, bb;
    std::string dummy;
    for(unsigned int i = 0; i < nX; i++) {
        for(unsigned int j = 0; j < nB; j++) {
            input >> x >> amu >> d >> u >> s >> c >> b >> db >> ub >> sb >> cb >> bb;
            std::getline(input,dummy);
            c1xP1xP1xfGrid[1]  -> AddPoint(i,j,d);
            c1xP1xP1xfGrid[2]  -> AddPoint(i,j,u);
            c1xP1xP1xfGrid[3]  -> AddPoint(i,j,s);
            c1xP1xP1xfGrid[4]  -> AddPoint(i,j,c);
            c1xP1xP1xfGrid[5]  -> AddPoint(i,j,b);
            c1xP1xP1xfGrid[6]  -> AddPoint(i,j,db);
            c1xP1xP1xfGrid[7]  -> AddPoint(i,j,ub);
            c1xP1xP1xfGrid[8]  -> AddPoint(i,j,sb);
            c1xP1xP1xfGrid[9]  -> AddPoint(i,j,cb);
            c1xP1xP1xfGrid[10] -> AddPoint(i,j,bb);
        }
    }
    input.close();
    return;
}

std::mutex testMutex;

void Process::ParallelCxFGrid(int k, int iX, Grid2D* cxfPlus, Grid2D* cxfMinus, PDF* pdf, Hoppet *h){
    double x = cxfPlus -> GetX(iX);
    for(int j = 0; j < nB; j++) {
        double amu = cxfPlus -> GetY(j);
        int nfEff = pdf -> NFL(amu); 

        if(fabs(k)>nfEff) {
            cxfPlus -> AddPoint(x,amu,0);
            cxfMinus -> AddPoint(x,amu,0);
            progress++;
            continue;
        }
        double conv = Conv(k,x,amu,nfEff,pdf,h);
        cxfPlus->AddPoint(x,amu,conv*x);
        if(k!=0){
            if(k==1||k==2) cxfMinus->AddPoint(x,amu,Conv(-k,x,amu,nfEff,pdf,h)*x);
            else cxfMinus -> AddPoint(x,amu,conv*x);
        }
        progress++;
    }
}

void Process::MatchGrids(std::vector<Grid3D*> gridResum, std::vector<Grid3D*> gridAsym) {
    std::vector<double> Q_ = gridResum[0] -> GetXAxis();
    std::vector<double> y_ = gridResum[0] -> GetYAxis();
    std::vector<double> qT_ = gridResum[0] -> GetZAxis();
  
    for(int i = 0; i < gridResum.size(); i++) {
        Grid3D* grid = new Grid3D(Q_.size(),y_.size(),qT_.size());
        grid -> InitGrid(Q_,y_,qT_);
        gridMatched.push_back(grid);
    }
    double qTCut = 2.5;

    std::vector<int> crossing(gridResum.size());
    std::vector<double> matchedPrev(gridResum.size());
    for(auto  Q : Q_) {
        for(auto y : y_) {
            std::fill(crossing.begin(),crossing.end(),0);
            std::fill(matchedPrev.begin(),matchedPrev.end(),0);
            for(auto qT : qT_) {
                for(int i = 0; i < gridResum.size(); i++) {
                    if(qT < qTCut) {
                        gridMatched[i] -> AddPoint(Q,y,qT,gridResum[i] -> FindPoint(Q,y,qT));
                    } else if(crossing[i] < 2) {
                        double matched = gridResum[i] -> FindPoint(Q,y,qT) - gridAsym[i] -> FindPoint(Q,y,qT);
                        gridMatched[i] -> AddPoint(Q,y,qT,matched);
                        if(matched*matchedPrev[i] < 0) crossing[i]++;
                        if(crossing[i] == 2) 
                            gridMatched[i] -> AddPoint(Q,y,qT,0);
                        else matchedPrev[i] = matched;
                    } else {
                        gridMatched[i] -> AddPoint(Q,y,qT,0);
                    }
                }
            }
        }
    }
}

void Process::WriteMatched(Settings *s) {
    std::vector<double> Q_ = gridMatched[0] -> GetXAxis();
    std::vector<double> y_ = gridMatched[0] -> GetYAxis();
    std::vector<double> qT_ = gridMatched[0] -> GetZAxis();

    std::string outFilename = s -> GetSetting<std::string>("gridName");
    ofstream outFile(outFilename);

    WriteHeader(outFile, 6);

    for(auto q : Q_) {
        for(auto y : y_) {
            for(auto qt : qT_) {
                outFile << q << "\t" << qt << "\t" << y << "\t";
                for(auto grid : gridMatched)
                    outFile << grid -> FindPoint(q, y, qt) << "\t";
                outFile << std::endl;
            }
        }
    }

}

void Process::InitCrossingGrid(Settings *settings) {
    Grid2D* crossingGrid = new Grid2D(nQ, nY);
    for(int i = 0; i < nQ; i++) {
        double Q = settings -> GetSetting<double>("Qmin")-10+(settings->GetSetting<double>("Qmax")-settings->GetSetting<double>("Qmin")+20)/nQ*i;
        for(int j = 0; j < nY; j++) {
            double y = settings -> GetSetting<double>("yMin")-2+(settings->GetSetting<double>("yMax")-settings->GetSetting<double>("yMin")+4)/nY*j;
            Brent b(this,Q,y,1E-3);
            double qtCross;
            try{
                qtCross = b.CalcRoot(10,settings->GetSetting<double>("qtMax"));
                if(std::abs(y) > YMaximum(Q,qtCross)) {
                    qtCross = settings->GetSetting<double>("qtMax");
                }
            } catch(const std::runtime_error& error) {
                qtCross = settings -> GetSetting<double>("qtMax");
            }
            crossingGrid -> AddPoint(Q,y, qtCross);
            ProgressBar((double)(i*nY+j)/(double)(nQ*nY));
        }
    }
}

void Process::InitGrid(std::vector<double> _Q, std::vector<double> _Qt, std::vector<double> _y) {
    std::cout << "Generating the resummation grid. This may take a few minutes..." << std::endl;
    std::vector<double> values;
    int i = 0;
    for(auto Q : _Q) {
        for(auto Qt : _Qt) {
            for(auto y : _y) {
                std::vector<double> point = {Q,Qt,y};
                values = Resum(point);
                if(incY) {
                    std::vector<double> asym = Asym(point,hoppet);
                    std::vector<double> pert = Pert(point);
                    for(auto a : asym) values.push_back(a);
                    for(auto p : pert) values.push_back(p);
                }
                grid.AddPoint(Q,Qt,y,values);
                ProgressBar((double)(i++)/(double)(_y.size()*_Qt.size()*_Q.size()));
            }
        }
    }
}

void Process::InitGrid(std::string name) {
    grid.Read(name);
}

void Process::SaveGrid() {
    TString name = ProcessName + "_" + PDFName + ".out";
    grid.Save(name);
}

void Process::SaveGrid(std::string name) {
    grid.Save(name);
}

void Process::SetC1C4() {
    switch(iCFlags){
        case 1:
            C2 = 1;
            C1 = C2*B0;
            C3 = B0;
            C4 = C2;
            break;
        case 2:
            C2 = 0.5;
            C1 = C2*B0;
            C3 = B0;
            C4 = C2;
            break;
        case 3:
            C2 = 0.25;
            C1 = C2*B0;
            C3 = B0;
            C4 = C2;
            break;
        case 4:
            C2 = 2.0;
            C1 = C2*B0;
            C3 = B0;
            C4 = C2;
            break;
        case 5:
            C2 = 1.0;
            C1 = 0.5;
            C3 = B0;
            C4 = C2;
            break;
        case 6:
            C2 = 1.0;
            C1 = C2*B0;
            C3 = 2.0*B0;
            C4 = C2;
            break;
        case 7:
            C2 = 2.0;
            C1 = C2*B0;
            C3 = 2.0*B0;
            C4 = C2;
            break;
        case 8:
            C2 = 0.5;
            C1 = C2*B0;
            C3 = 2.0*B0;
            C4 = C2;
            break;
        default:
            throw std::runtime_error("Process: Invalid iCFlag");
    }
}

std::function<double(double*,double)> Process::GetXSect() {
    auto func = [this](double *x, double wgt){ return XSect(x, wgt); };
    return func;
}

std::mutex PhaseSpaceLock;

double Process::XSect(double *x, double wgt) {
    //    PhaseSpaceLock.lock();
    std::vector<double> Point;
    std::vector<TLorentzVector> momenta;
    double PSwt = ps.Wresph(x,gamB, Point, momenta);
    //    std::vector<double> Point = ps.GetPSPoint();
    //    std::vector<TLorentzVector> momenta = ps.GetMomentum(); 
    //    PhaseSpaceLock.unlock();

    if(YMaximum(Point[0],Point[1]) < std::abs(Point[2])) return 0;
    //std::vector<double> PointCalc = {Point[0], Point[1], Point[2]};
    if(PSwt == 0) return 0;
    //std::vector<double> resum(nModesResum), pert(nModesPert), asym(nModesAsym);
    //pert = Pert(PointCalc);
    double wgt2[7];

    //    if(crossingGrid -> GetPoint(Point[0],Point[2],4,4) < Point[1]) {
    //        wgt2[0] = 0;
    //        wgt2[1] = 0;
    //        wgt2[2] = pert[0];
    //        wgt2[5] = pert[1];
    //    } else {
    //resum = Resum(PointCalc);
    //asym = Asym(PointCalc);
    //wgt2[0] = resum[0];
    //wgt2[1] = resum[1];
    //        wgt2[2] = pert[0]-asym[0];
    //        wgt2[3] = pert[2];
    //        wgt2[4] = pert[3];
    //        wgt2[5] = pert[1]-asym[1];
    //        wgt2[6] = pert[4];
    //    }

    for(int i = 0; i < gridMatched.size(); i++) {
        wgt2[i] = gridMatched[i] -> Interpolate(Point[0], Point[2], Point[1]);
    }

    double PointME[3] = {Point[0],Point[3],Point[4]};
    double MEwt = ME(PointME,wgt2);

    //    std::cout << Point[0] << "\t" << Point[1] << "\t" << Point[2] << "\t" << resum[0] << std::endl;

    std::vector<Particle*> particles;
    for(size_t i = 0; i < momenta.size(); i++){
        Particle *p = new Particle(PID[i],momenta[i]);
        particles.push_back(p);
    }

    if(WriteRoot) root -> AddData(particles, PSwt*MEwt);


    return MEwt*PSwt;
}

double Process::YMaximum(double q, double qT) {
    double t1 = ECM*ECM;
    double t2 = sqrt(qT*qT+q*q);
    double t3 = 2*ECM*t2;

    return acosh(t1/t3);
}

std::mutex MapLock;

double Process::SearchSudMap(double b,  double Q) {
    auto x = std::make_tuple(b,Q);
    auto it = SudMap.find(x);
    double fx;
    if(it == SudMap.end()) {
        fx = Sudakov(b,Q);
        MapLock.lock();
        SudMap[x] = fx;
        MapLock.unlock();
    } else {
        fx = it->second;
    }
    return fx;
}

double Process::SearchCxFMap(int i, double xin, double mu, int nf) {
    auto x = std::make_tuple(xin,mu,i,nf);
    auto it = CxFMap.find(x);
    double fx;
    if(it == CxFMap.end()) {
        fx = Conv(i,xin,mu,nf,pdf,hoppet);
        CxFMap[x] = fx;
    } else {
        fx = it->second;
    }
    return fx;
}

double Process::pyalem(double Q) {
    double Q2 = Q*Q;
    double aempi=ewAlpha/(3.0*M_PI);
    double rpigg;
    if(Q2 < 2E-6) {
        rpigg = 0;
    } else if(Q2 < 0.09) {
        rpigg=aempi*(13.4916+log(Q2))+0.00835*log(1+Q2);
    } else if(Q2 < 9.0) {
        rpigg=aempi*(16.32+2*log(Q2))+0.00238*log(1+3.927*Q2);
    } else if(Q2 < 1E4) {
        rpigg=aempi*(13.4955+3*log(Q2))+0.00165+0.00299*log(1+Q2);
    } else {
        rpigg=aempi*(13.4955+3.0*log(Q2))+0.00221+0.00293*log(1+Q2);
    }

    return ewAlpha/(1.0-rpigg);
}
