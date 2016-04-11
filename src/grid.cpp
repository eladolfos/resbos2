#include "grid.h"
#include "error.h"
#include "log.h"

#define ncMAX 20

void readinfile(LOGGER::teestream &out, std::string filename) {
    std::ifstream infile;
    infile.open(filename.c_str());
    std::string line;

    if(infile.is_open()) {
        out << " Read from input file ------------------------------------------- " << std::endl;
        while(std::getline(infile,line)) {
            out << line << std::endl;
        }
        infile.close();
        out << " ---------------------------------------------------------------- " << std::endl;
    } else {
        error(" File cannont be opened, check to make sure " + filename + " exists.", 2);
    }
    return;
}

Grid::Grid(std::string file, int type) {
    filename = file;
    fileType = type;
}

void Grid::openFile() {
    grid.open(filename.c_str());
    if(!grid.is_open()) {
        error(" File cannot be opened, check to make sure " + filename + " exists.", 2);
    }
}


void Grid::closeFile() {
    grid.close();
}

void Grid::checkSum(LOGGER::teestream &out) {
    out << " Checking consistency of " << filename << std::endl;

    //Find out the length of the header
    iHeadLen();

    //Determine the number of data columns in the file
    column();

    //Determine the length of the file, and the number of Q points in the grid
    getFileLength();
    lengthFile = length;
    nq = sample(1);

    //Determine the number of y points in the grid
    lengthFile /= nq;
    ny = sample(3);

    //Determine the number of qT points in the grid
    lengthFile /= ny;
    nqt = sample(2);

    //Check to make sure that the product of nq*ny*nqt is the same as the filelength-header
    if(length == nq*ny*nqt) {
        out << " File checksum OK " << std::endl;
    } else {
        error(" File checksum BAD. The grid file is corrupt! ", 4);
    }

    return;
}

void Grid::iHeadLen() {
    lHead = 0;

    std::string line;

    if(grid.is_open()) {
        while(line.find(" Q,qT,y") == std::string::npos) {
            std::getline(grid,line);
            lHead=lHead+1;
        }
        grid.clear();
        grid.seekg(0, std::ios::beg);
    } else {
        error(" File cannot be opened, check to make sure " + filename + " exists.", 2);
    }

    return;
}

void Grid::column() {
    double A[ncMAX];

    std::string line;

    for(int i=0; i<lHead; i++) {
        std::getline(grid,line);
    }

    grid >> line;
    A[0] = std::atof(line.c_str());
    for(int i=1; i<ncMAX; i++) {
        grid >> line;
        A[i] = std::atof(line.c_str());
        if(A[i] == A[0]) {
            nc = i;
            grid.clear();
            grid.seekg(0, std::ios::beg);
            return;
        }
    }
    grid.close();
    error(" Error finding same Q. Check to ensure grid file is not corrupt.", 4);
}

void Grid::getFileLength() {
    std::string line;
    length = 0;

    if(grid.is_open()) {
        for(int i = 0; i<lHead; i++) {
            std::getline(grid,line);
        }
        while(std::getline(grid,line)) {
            ++length;
        }

        grid.clear();
        grid.seekg(0, std::ios::beg);

        return;
    } else {
        error(" File cannont be opened, check to make sure " + filename + " exists.", 3);
    }
}

int Grid::sample(int iComp) {
    double A[ncMAX], D=-100.0, Q;
    int number = 0;

    std::string line;

    if(grid.is_open()) {
        //Skip over header
        for(int i=0; i<lHead; i++) {
            std::getline(grid, line);
        }
        for(int i=0; i<lengthFile; i++) {
            for(int j=0; j<nc; j++) {
                grid >> line;
                A[j]=std::atof(line.c_str());
                Q = A[0];
            }
            if(A[iComp-1] > D) {
                D = A[iComp-1];
                number++;
            }
        }
        if(iComp == 3) {
            for(int j=0; j<nc; j++) {
                grid >> line;
                A[j]=std::atof(line.c_str());
                if(A[0] == Q) {
                    error(" File checksum BAD. The grid file is corrupt!", 4);
                }
            }
        }
    } else {
        error(" File cannot be opened, check to make sure " + filename + " exists.", 2);
    }

    grid.clear();
    grid.seekg(0, std::ios::beg);

    return number;
}

void Grid::WPiece(Settings* settings)
{
  std::string line;
  std::getline(grid,line);

  if(lHead == 16)
  {
    std::cout << " Legacy v2.2 or earlier header" << std::endl;
    grid >> settings -> energy >> settings -> iBeam >> line;
    grid >> settings -> LTOpt >> settings -> iProc;
    settings -> iLV = 1; 
  }
  else if(lHead == 15)
  {
    std::cout << " Legacy v2.3 or later header" << std::endl;
    grid >> settings -> energy >> settings -> iBeam >> settings -> LTOpt;
    grid >> settings -> iProc >> settings -> iResScheme;
    grid >> line >> line >> line >> line >> line >> line;
    settings -> iResScheme = 1;
    settings -> iLV = 2;
  }
  else
  {
    error(" Header length invalid", 8);
  }

  grid >> settings -> iSet >> settings -> iNonpert >> settings -> iFlag_C3;
  grid >> settings -> C1 >> settings -> C2 >> settings -> C3 >> settings -> C4;
  grid >> settings -> KinCorr;
  std::getline(grid,line);
  std::getline(grid,line);

  grid >> settings -> xMTop >> settings -> xMWGrid >> settings -> xMZGrid;
  grid >> settings -> xMHiggs >> line >> line;

  grid >> settings -> boson >> line;

  std::getline(grid,line);
  std::getline(grid,line);

  if(settings -> iLV == 1)
  {
    settings -> h1L = 0;
    grid >> line >> line >> line >> settings -> nSudAB >> settings -> nWilC >> settings -> iSud;
    grid >> line;
    std::getline(grid,line);
    std::getline(grid,line);
  }
  else
  {
    grid >> line >> settings -> h1L >> line >> line >> line >> line >> line >> line >> line;
    grid >> settings -> nSudA >> settings -> nSudB >> settings -> nWilC >> settings -> iSud;
    grid >> line;
    std::getline(grid,line);
  }

  std::cout << " Input parameters from the grid header:" << std::endl;
  std::cout << "  ECMC = " << settings -> energy << std::endl;
  std::cout << "  iBeam, LTOpt, iProc = " << settings -> iBeam << " ";
  std::cout << settings -> LTOpt << " " << settings -> iProc << std::endl;
  std::cout << "  iResScheme, h1l = " << settings -> iResScheme << " " << settings -> h1L << std::endl;
  std::cout << "  iSet, iNonpert, iFlag_C3, KinCorr = " << settings -> iSet << " ";
  std::cout << settings -> iNonpert<< " " << settings -> iFlag_C3 << " ";
  std::cout << settings -> KinCorr << std::endl;
  std::cout << "  C1, C2, C3, C4 = " << settings -> C1 << " " << settings -> C2 << " ";
  std::cout << settings -> C3 << " " << settings -> C4 << std::endl;
  std::cout << "  Boson type = " << settings -> boson << std::endl;
  if(lHead == 16)
  {
    std::cout << "  N_SUD_AB, N_WIL_C, I_SUD = " << settings -> nSudAB << " ";
    std::cout << settings -> nWilC << " " << settings -> iSud << std::endl;
  }
  else if(lHead == 15)
  {
    std::cout << "  N_SUD_A, N_SUD_B, N_WIL_C, I_SUD = " << settings -> nSudA << " ";
    std::cout << settings -> nSudB << " " << settings -> nWilC << " " << settings -> iSud << std::endl;
  }
 
  return;
}

void Grid::YPiece()
{
  std::string line;
  for(int i=0; i<15; i++)
    std::getline(grid,line);

  return;
}

void Grid::preReadIn() {
    iD[0] = length/nq/ny;
    iD[1] = ny + 1;
    iD[2] = nq - 1;

    return;
}

void Grid::ReadIn(Settings *s, MGrid *m, LOGGER::teestream &out) {
    out << " The length of the header is " << lHead << std::endl;

    grid.clear();
    grid.seekg(0, std::ios::beg);

    if(fileType == 0) {
        WPiece(s);
        m -> iD[0] = iD[0];
        m -> iD[1] = iD[1];
        m -> iD[2] = iD[2];
        m -> reserve(iD[0], iD[1], iD[2]);
    } else if(fileType == 1) {
        YPiece();
        m -> iY[0] = iD[0];
        m -> iY[1] = iD[1];
        m -> iY[2] = iD[2];
        m -> reserveY(iD[0], iD[1], iD[2]);
    } else {
        error(" Invalid grid file", 5);
    }

    if(s -> LTOpt == -1) s -> NPart = 14;
    else if(s -> LTOpt == 0 || s -> LTOpt == 4) s -> NPart = 11;
    else if(s -> LTOpt == 2) s -> NPart = 12;
    else if(s -> LTOpt == 1) s -> NPart = 13;
    else error(" No such LTOpt: " + s->LTOpt, 11);

    out << " Reading content of " << filename << std::endl;

    double Q_V = -10.0;
    int iq = -1;
    double A[nc];
    bool next = true;

    for(int k=0; k<iD[2]+1; k++) {
        for(int j=0; j<iD[1]-1; j++) {
            next = true;
            // Add point for qt = 0 for each Q value
            m -> AddQT0(fileType);
            for(int i=0; i<iD[0]; i++) {
                for(int n=0; n<nc; n++) {
                    grid >> A[n];
                }
                if(Q_V != A[0]) {
                    Q_V = A[0];
                    iq++;
                }
                m -> AddValue(Q_V,A,fileType,iq,next);
                next = false;
            }
        }
    m -> SetEndpoints(fileType,iq);
    }

    // Check to see if rapidity is one-sided
    m -> CheckRapidity(fileType);

    if(m->YOneSided()) {
        if(s -> boson != "A0" && s -> boson != "AA" && s-> boson != "AG" && s -> boson != "ZZ"
           && s -> boson != "ZG" && s -> boson != "H0" && s -> iBeam != 1) {
            std::cout << s -> boson << " " << s -> iBeam << std::endl;
            error(" Can y one sided grid files be used for this process?", 5);
        }
    }

    //for(int jj = 0; jj < iD[0]+1; jj++) {
    //    if(s -> boson != "AA" && s -> iBeam != 0) {
    //        if(YOneSide) {
    //            if(fileType == 0) {
    //                m -> YAS[jj][0][iq] = m -> YAS[jj][2][iq];
    //                m -> YAA[jj][0][iq] = m -> YAA[jj][2][iq];
    //                m -> YASD[jj][0][iq] = m -> YASD[jj][2][iq];
    //                m -> YAAD[jj][0][iq] = m -> YAAD[jj][2][iq];
    //            } else {
    //                for(int ii=0; ii<7; ii++) {
    //                    m -> YAY[jj][0][iq][ii] = m -> YAY[jj][2][iq][ii];
    //                }
    //            }
    //        }
    //    }
    //}

    //if(iD[2] == 0)
    //{
    //    s -> iOneQ = 1;
    //    iD[2] = iD[2] + 3;
    //    std::cout << " +---------------------------------+" << std::endl;
    //    std::cout << " | The V width is taken to be ZERO |" << std::endl;
    //    std::cout << " +---------------------------------+" << std::endl;
    //    double ep = 0.001;
    //    if(fileType == 0) {
    //        for(int ii = 1; ii < 4; ii++){
    //            m -> X3A[ii] = m -> X3A[0] + ii*ep;
    //        }
    //        for(int i = 0; i < iD[0] + 2; i++){
    //            for(int j = 0; j < iD[1] + 2; j++){
    //                for(int k = 1; k < iD[2] + 2; k++){
    //                    m -> YAS[i][j][k] = m -> YAS[i][j][0];
    //                    m -> YAA[i][j][k] = m -> YAA[i][j][0];
    //                    m -> YASD[i][j][k] = m -> YASD[i][j][0];
    //                    m -> YAAD[i][j][k] = m -> YAAD[i][j][0];
    //                }
    //            }
    //        }
    //    } else {
    //        for(int ii = 1; ii < 4; ii++){
    //            m -> X3Y[ii] = m -> X3Y[0] + ii*ep;
    //        }
    //        for(int i = 0; i < iD[0] + 2; i++){
    //            for(int j = 0; j < iD[1] + 2; j++){
    //                for(int k = 1; k < iD[2] + 2; k++){
    //                    for(int ii = 0; ii < 7; ii++){
    //                        m -> YAY[i][j][k][ii] = m -> YAY[i][j][0][ii];
    //                    }
    //                }
    //            }
    //        }
    //    }
    //}

    m -> SetMinMax(fileType,s);

    return;  
}


inline void MGrid::AddValue(double Q_V, double* A, int fileType, int iq, bool next){
    // W Piece
    if(fileType == 0) {
        if(X3A.size() == 0 ) {
            X3A.push_back(Q_V);             // Q
        } else if(X3A.back() != Q_V) {
            X3A.push_back(Q_V);             // Q
        }
        if(X1A.size() != iD[0]+1) X1A.push_back(A[1]);              // q_T
        if(next && iq == 0) X2A.push_back(A[2]);                // y
        YAS.push_back(A[3]);                // CSS L0
        YAA.push_back(A[4]);                // CSS A3
        YASD.push_back(A[5]);               // CSS delta L0 for WW only
        YAAD.push_back(A[6]);               // CSS delta A3 for WW only

    // Y Piece
    } else {                                
        if(X3Y.size() == 0 ) {
            X3Y.push_back(Q_V);             // Q
        } else if(X3Y.back() != Q_V) {
            X3Y.push_back(Q_V);             // Q
        }
        if(X1Y.size() != iY[0]) X1Y.push_back(A[1]);              // q_T
        if(next && iq == 0) X2Y.push_back(A[2]);                // y

        // Y Terms
        YAY[0].push_back(A[5]-A[3]);        // regular L0 piece
        YAY[1].push_back(A[7]);             //         A1 piece
        YAY[2].push_back(A[8]);             //         A0 = A2 piece
        YAY[3].push_back(A[6]-A[4]);        // regular A3 piece
        YAY[4].push_back(A[9]);             //         A4 piece

        // Perturbative Terms
        YAY[5].push_back(A[5]);             // perturbative L0 piece
        YAY[6].push_back(A[6]);             // perturbative A3 piece
    }
}

inline void MGrid::CheckRapidity(int fileType) {
    if(fileType == 0) {
        if(abs(this -> X2A[0]) < 0.000001) YOneSide = true;
        else YOneSide = false;
    } else {
        if(abs(this -> X2Y[0]) < 0.000001) YOneSide = true;
        else YOneSide = false;
    }
}

inline void MGrid::AddQT0(int fileType) {
    if(fileType == 0) {
        YAS.push_back(0);
        YAA.push_back(0);
        YASD.push_back(0);
        YAAD.push_back(0);
    } else {
        for(int ii = 0; ii < 7; ii++) {
            YAY[ii].push_back(0);
        
        
        } 
    }

}

void MGrid::SetEndpoints(int fileType, int iq) {
    if(iq == 1) {
        if(fileType == 0) {
            X2A.insert(X2A.begin(),X2A[0]-fabs(X2A[1]-X2A[0]));
            X2A.insert(X2A.end(),X2A[iD[1]-1]+fabs(X2A[iD[1]-1]-X2A[iD[1]-2]));
        } else {
            X2Y.insert(X2Y.begin(),X2Y[0]-fabs(X2Y[1]-X2Y[0]));
            X2Y.insert(X2Y.end(),X2Y[iD[1]-1]+fabs(X2Y[iD[1]-1]-X2Y[iD[1]-2]));
        }
    }
    if(fileType == 0) {
        std::vector<double> addYASFront;
        std::vector<double> addYASBack;
        std::vector<double> addYAAFront;
        std::vector<double> addYAABack;
        std::vector<double> addYASDFront;
        std::vector<double> addYASDBack;
        std::vector<double> addYAADFront;
        std::vector<double> addYAADBack;
        for(int jj = 0; jj < iD[0]+1; jj++) {
                addYASFront.push_back(YAS[jj+iq*(iD[1]+1)*(iD[0]+1)]);
                addYASBack.push_back(YAS[YAS.size()-iD[0]-1+jj]);
                addYAAFront.push_back(YAA[jj+iq*(iD[1]+1)*(iD[0]+1)]);
                addYAABack.push_back(YAA[YAA.size()-iD[0]-1+jj]);
                addYASDFront.push_back(YASD[jj+iq*(iD[1]+1)*(iD[0]+1)]);
                addYASDBack.push_back(YASD[YASD.size()-iD[0]-1+jj]);
                addYAADFront.push_back(YAAD[jj+iq*(iD[1]+1)*(iD[0]+1)]);
                addYAADBack.push_back(YAAD[YAAD.size()-iD[0]-1+jj]);
        }
        YAS.insert(YAS.begin()+iq*(iD[1]+1)*(iD[0]+1),addYASFront.begin(),addYASFront.end());
        YAS.insert(YAS.end(),addYASBack.begin(),addYASBack.end());
        YAA.insert(YAA.begin()+iq*(iD[1]+1)*(iD[0]+1),addYAAFront.begin(),addYAAFront.end());
        YAA.insert(YAA.end(),addYAABack.begin(),addYAABack.end());
        YASD.insert(YASD.begin()+iq*(iD[1]+1)*(iD[0]+1),addYASDFront.begin(),addYASDFront.end());
        YASD.insert(YASD.end(),addYASDBack.begin(),addYASDBack.end());
        YAAD.insert(YAAD.begin()+iq*(iD[1]+1)*(iD[0]+1),addYAADFront.begin(),addYAADFront.end());
        YAAD.insert(YAAD.end(),addYAADBack.begin(),addYAADBack.end());
    } else {
        std::vector<double> addFront[7];
        std::vector<double> addBack[7];
        for(int ii = 0; ii < 7; ii++) {
            for(int jj = 0; jj < iD[0]+1; jj++) {
                addFront[ii].push_back(YAY[ii][jj+iq*(iD[1]+1)*(iD[0]+1)]);
                addFront[ii].push_back(YAY[ii][YAY[ii].size()-(iD[0]+1)+jj]);
            }
            YAY[ii].insert(YAY[ii].begin()+iq*(iD[1]+1)*(iD[0]+1),addFront[ii].begin(),addFront[ii].end());
            YAY[ii].insert(YAY[ii].end(),addBack[ii].begin(),addBack[ii].end());
        }
     }
}

inline void MGrid::SetMinMax(int fileType, Settings *s) {
    if(fileType == 0) {
        s -> qTMin = X1A[0];
        s -> qTMax = X1A[iD[0]];
        s -> YBMax = X2A[iD[1]];
        s -> QMin = X3A[0];
        s -> QMax = X3A[iD[2]];
    } else {
        s -> qTMXY = X1Y[iY[0]];
    }
}

void MGrid::MatchGrids(const Settings *s) {
    if(s -> iMatchOut == 1) std::cout << " Writing Matched grid: " << std::endl;

    double Q, qT, y;

    for(int iq = 0; iq < X3Y.size(); iq++) {
        Q = X3Y.at(iq);
        if(Q < X3A.at(iD[2])) {
            for(int iy = 0; iy < X2Y.size(); iy++) {
                y = X2Y.at(iy);
                if(y < X2A.at(iD[1])) {
                    if(s -> boson == "AA" || s -> boson == "AG" || s -> boson == "ZZ" || 
                       s -> boson == "ZG" || s -> boson == "WW_UUB" || s -> boson == "WW_DDB") {
                    } else {
                        YAY[0].at(iy*X1Y.size()+iq*X1Y.size()*X2Y.size()) = 0;
                        YAY[3].at(iy*X1Y.size()+iq*X1Y.size()*X2Y.size()) = 0;
                    }

                    iCrossS = 0;
                    iCrossA = 0;

                    Tot0Prev = 0;
                    Tot3Prev = 0;

                    for(int iqt = 1; iqt < X1Y.size(); iqt++) {
                        qT = X1Y.at(iqt);
                        if(qT < X1A.at(iD[0])) {
                            ThreeDInterp(Q,qT,y);

                            Tot0 = SigS + YAY[0].at(iqt+iy*X1Y.size()+iq*X1Y.size()*X2Y.size());
                            Tot3 = SigA + YAY[3].at(iqt+iy*X1Y.size()+iq*X1Y.size()*X2Y.size());
                            Per0 = YAY[5].at(iqt+iy*X1Y.size()+iq*X1Y.size()*X2Y.size());
                            Per3 = YAY[6].at(iqt+iy*X1Y.size()+iq*X1Y.size()*X2Y.size());
                            Per0Prev = YAY[5].at(iqt+iy*X1Y.size()+iq*X1Y.size()*X2Y.size()-1);
                            Per0Prev = YAY[6].at(iqt+iy*X1Y.size()+iq*X1Y.size()*X2Y.size()-1);

                            double qtvLowCut = s -> qtVsep;

                            if(Per0Prev - Tot0Prev != 0 && qT > qtvLowCut &&
                                    (Per0 - Tot0)*(Per0Prev - Tot0Prev) < 0) iCrossS++;

                            if(Per3Prev - Tot3Prev != 0 && qT > qtvLowCut &&
                                    (Per3 - Tot3)*(Per3Prev - Tot3Prev) < 0) iCrossA++;

                            if(iCrossS < 2) {
                                if(qT > qtvLowCut) YAY[0].at(iqt+iy*iY[0]+iq*iY[0]*iY[1]) = Tot0;
                                else YAY[0].at(iqt+iy*iY[0]+iq*iY[0]*iY[1]) = SigS;
                            } else if(iCrossS >= 2) YAY[0].at(iqt+iy*iY[0]+iq*iY[0]*iY[1]) = Per0;

                            if(iCrossA < 2) {
                                if(qT > qtvLowCut) YAY[3].at(iqt+iy*iY[0]+iq*iY[0]*iY[1]) = Tot3;
                                else YAY[3].at(iqt+iy*iY[0]+iq*iY[0]*iY[1]) = SigA;
                            } else if(iCrossA >= 2) YAY[3].at(iqt+iy*iY[0]+iq*iY[0]*iY[1]) = Per3;

                            if(s -> iMatchOut == 1) {
                                std::cout << X3Y.at(iq) << "\t" << X1Y.at(iqt) << "\t" << X2Y.at(iy);
                                std::cout <<  "\t" << SigS << "\t" << Tot0 << "\t" << Per0 << "\t";
                                std::cout << YAY[0].at(iqt+iy*iY[0]+iq*iY[0]*iY[1]) << "\t" << iCrossS << std::endl;
                            }


                            Tot0Prev = Tot0;
                            Tot3Prev = Tot3;
                        }
                    }
                }
            }
        }
    }
}

void MGrid::ThreeDInterp(double Q, double qT, double y) {
    int nTI = 0;
    std::vector<double> YDAS, YDAA;
    std::vector<double> x1, x2, x3;


    double DsigS, DErrSgS, DsigA, DErrSgA;

    lQT = locate(qT, X1A);
    lY = locate(y, X2A);
    lQ = locate(Q, X3A);

    if(fabs((X1A.at(iD[0])-qT)*(qT-X1A.at(0))) < 0.0E-9 ||
       fabs((X2A.at(iD[1])- y)*( y-X2A.at(0))) < 0.0E-9 ||
       fabs((X3A.at(iD[2])- Q)*( Q-X3A.at(0))) < 0.0E-9) {
        std::cout << " Warning from 3DInterp: Extrapolation used" << std::endl;
        std::cout << " Q, qT, y = " << Q << ", " << qT << ", " << y << std::endl;
        std::cout << " lQ, lQT, lY = " << lQ-X3A.begin() << ", " << lQT-X1A.begin() << ", " << lY-X2A.begin() << std::endl;
        std::cout << " iD[2], iD[0], iD[1] = " << iD[2] << ", " << iD[0] << ", " << iD[1] << std::endl;
    }

    if(lQT-X1A.begin() < NqTIntp/2) lQT = NqTIntp/2 + X1A.begin();
    else if(lQT-X1A.begin() > iD[0] - NqTIntp/2 - 1) lQT = iD[0] - NqTIntp/2 + X1A.begin();
    if( lY-X2A.begin() < NYIntp/2) lY = NYIntp/2 + X2A.begin();
    else if( lY-X2A.begin() > iD[1] - NYIntp/2 - 1) lY = iD[1] - NYIntp/2 + X2A.begin();
    if( lQ-X3A.begin() < NQIntp/2) lQ = NQIntp/2 + X3A.begin();
    else if( lQ-X3A.begin() > iD[2] - NqTIntp/2 - 1) lQ = iD[2] - NQIntp/2 + X3A.begin();
    
    if(lQT-X1A.begin() == iD[0]/2) lQT = iD[0]/2 + 1 + X1A.begin();

    for(int i = 0; i < NqTIntp; i++) x1.push_back(X1A.at(lQT-X1A.begin()+i-NqTIntp/2));
    for(int i = 0; i < NYIntp; i++) x2.push_back(X2A.at(lY-X2A.begin()+i-NYIntp/2));
    for(int i = 0; i < NQIntp; i++) x3.push_back(X3A.at(lQ-X3A.begin()+i-NQIntp/2));

    for(int i = 0; i < NqTIntp; i++) {
        for(int j = 0; j < NYIntp; j++) {
            for(int k = 0; k < NQIntp; k++) {
                YDAS.push_back(YAS.at(lQT-NqTIntp/2+i-X1A.begin()+(lY-X2A.begin()-NYIntp/2+j)*X1A.size()+X1A.size()*X2A.size()*(lQ-X3A.begin()-NQIntp/2 +k)));
                YDAA.push_back(YAA.at(lQT-NqTIntp/2+i-X1A.begin()+(lY-X2A.begin()-NYIntp/2+j)*X1A.size()+X1A.size()*X2A.size()*(lQ-X3A.begin()-NQIntp/2 +k)));
            }
        }
    }

    SigS = polin3(NqTIntp,NYIntp,NQIntp,qT,Q,y,YDAS,x1,x3,x2);
    SigA = polin3(NqTIntp,NYIntp,NQIntp,qT,Q,y,YDAA,x1,x3,x2);
}

void MGrid::ThreeYInterp(double Q, double qT, double y) {
    int nTI = 1;
    std::vector<double> YDAS, YDAA;
    std::vector<double> x1, x2, x3;

    double DSigS, DErrSgS, DSigA, DErrSgA;

    lQT = locate(qT, X1A);
    lY = locate(y, X2A);
    lQ = locate(Q, X3A);

    if(fabs((X1A.at(iD[0])-qT)*(qT-X1A.at(0))) < 0.0E-9 ||
       fabs((X2A.at(iD[1])- y)*( y-X2A.at(0))) < 0.0E-9 ||
       fabs((X3A.at(iD[2])- Q)*( Q-X3A.at(0))) < 0.0E-9) {
        std::cout << " Warning from 3DInterp: Extrapolation used" << std::endl;
        std::cout << " Q, qT, y = " << Q << ", " << qT << ", " << y << std::endl;
        std::cout << " lQ, lQT, lY = " << lQ-X3A.begin() << ", " << lQT-X1A.begin() << ", " << lY-X2A.begin() << std::endl;
        std::cout << " iD[2], iD[0], iD[1] = " << iD[2] << ", " << iD[0] << ", " << iD[1] << std::endl;
    }

    if(lQT-X1A.begin() < NqTIntp/2) lQT = NqTIntp/2 + X1A.begin();
    else if(lQT-X1A.begin() > iD[0] - NqTIntp/2 - 1) lQT = iD[0] - NqTIntp/2 + X1A.begin();
    if( lY-X2A.begin() < NYIntp/2) lY = NYIntp/2 + X2A.begin();
    else if( lY-X2A.begin() > iD[1] - NYIntp/2 - 1) lY = iD[1] - NYIntp/2 + X2A.begin();
    if( lQ-X3A.begin() < NQIntp/2) lQ = NQIntp/2 + X3A.begin();
    else if( lQ-X3A.begin() > iD[2] - NqTIntp/2 - 1) lQ = iD[2] - NQIntp/2 + X3A.begin();
    
    if(lQT-X1A.begin() == iD[0]/2) lQT = iD[0]/2 + 1 + X1A.begin();

    for(int i = 0; i < NqTIntp; i++) x1.push_back(X1A.at(lQT-X1A.begin()+i-NqTIntp/2));
    for(int i = 0; i < NYIntp; i++) x2.push_back(X2A.at(lY-X2A.begin()+i-NYIntp/2));
    for(int i = 0; i < NQIntp; i++) x3.push_back(X3A.at(lQ-X3A.begin()+i-NQIntp/2));

    for(int i = 0; i < NqTIntp; i++) {
        for(int j = 0; j < NYIntp; j++) {
            for(int k = 0; k < NQIntp; k++) {
                YDAS.push_back(YAS.at(lQT-NqTIntp/2+i-X1A.begin()+(lY-X2A.begin()-NYIntp/2+j)*X1A.size()+X1A.size()*X2A.size()*(lQ-X3A.begin()-NQIntp/2 +k)));
                YDAA.push_back(YAA.at(lQT-NqTIntp/2+i-X1A.begin()+(lY-X2A.begin()-NYIntp/2+j)*iD[0]+iD[0]*iD[1]*(lQ-X3A.begin()-NQIntp/2 +k)));
            }
        }
    }

    SigS = polin3(NqTIntp,NYIntp,NQIntp,qT,y,Q,YDAS,x1,x2,x3);
    SigA = polin3(NqTIntp,NYIntp,NQIntp,qT,y,Q,YDAA,x1,x2,x3);

    SigY[0] = DSigS;
    ErrSgY = DErrSgS;
    SigY[1] = DSigA;
    if(DErrSgA > ErrSgY) ErrSgY = DErrSgA;

//    nPiece = 3;
}
