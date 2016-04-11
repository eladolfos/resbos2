#ifndef GRID_H
    #define GRID_H

    #define MD1 200
    #define MD2 100
    #define MD3 100

    #include <cstdlib>
    #include <iostream>
    #include <fstream>
    #include <algorithm>
    #include <iterator>

    #include "log.h"
    #include "settings.h"
    #include "interpolate.h"
    #include <ctime>

    class Settings;
    class MGrid;

    class Grid {
        public:
            Grid(std::string file, int type);
            void openFile();
            void closeFile();
            void checkSum(LOGGER::teestream &out);
            void preReadIn();
            void ReadIn(Settings *s, MGrid *mgrid, LOGGER::teestream &out);
            inline int GetNy() { return ny; };
            inline int GetNq() { return nq; };
            inline int GetNqt() { return nqt; };

        private:
            // Variables
            int lHead, nc, length, ny, nq, nqt, fileType;
            int iD[3];
            std::string filename;
            std::ifstream grid;
            int lengthFile;

            // Functions
            void iHeadLen();
            void column();
            void getFileLength();
            int sample(int iComp);
            void WPiece(Settings *s);
            void YPiece();
    };

    class MGrid {
        public:
            double SigS, SigA, ErrSgS, ErrSgA;
            double SigY[5], ErrSgY;
            double iCrossS, iCrossA;
            double Tot0Prev, Tot3Prev, Tot0, Tot3;
            double Per0, Per3, Per0Prev, Per3Prev;
            static const int NqTIntp = 4;
            static const int NYIntp = 4;
            static const int NQIntp = 4;
            std::vector<double>::iterator lQT, lY, lQ;
            int iD[3], iY[3];

            void MatchGrids(const Settings *s);
            void ThreeDInterp(double Q, double qT, double y);
            void ThreeYInterp(double Q, double qT, double y);
            inline void AddValue(double Q_V, double* A, int fileType, int iq, bool next);
            inline void AddQT0(int fileType);
            inline void CheckRapidity(int fileType);
            inline bool YOneSided() { return YOneSide; };
            void SetEndpoints(int fileType, int iq);
            inline void SetMinMax(int fileType, Settings *s);
            inline double getX1A(std::vector<double>::iterator it) 
                {return X1A.at(it-X1A.begin());};
            inline double getX1A(int it) {return X1A.at(it);};
            inline double getX2A(std::vector<double>::iterator it) 
                {return X2A.at(it-X2A.begin());};
            inline double getX2A(int it) {return X2A.at(it);};
            inline double getX3A(std::vector<double>::iterator it) 
                {return X3A.at(it-X3A.begin());};
            inline double getX3A(int it) {return X3A.at(it);};
            inline void reserve(int nqt, int ny, int nq) {
                X3A.reserve(nq+1);
                X2A.reserve(ny+2);
                X1A.reserve(nqt+1);
                YAS.reserve((nqt+1)*(ny+2)*(nq+1));
                YAA.reserve((nqt+1)*(ny+2)*(nq+1));
                YASD.reserve((nqt+1)*(ny+2)*(nq+1));
                YAAD.reserve((nqt+1)*(ny+2)*(nq+1));
                X1A.push_back(0);
            };
            inline void reserveY(int nqt, int ny, int nq) {
                X3Y.reserve(nq+1);
                X2Y.reserve(ny+2);
                X1Y.reserve(nqt+1);
                for(int i = 0; i < 7; i++){
                    YAY[i].reserve((nqt+1)*(ny+2)*(nq+1));
                }
                X1Y.push_back(0);
            };
            void PrintGrid(int fileType) {
                std::cout << iD[0] << " " << iD[1] << " " << iD[2] << std::endl;
                std::cout << X3A.size() << " " << X2A.size() << " " << X1A.size() << std::endl;
                if(fileType == 0) std::cout << YAS.size() << " " << YAA.size() << std::endl;
                else std::cout << YAY[0].size() << std::endl;
                for(int iq = 0; iq < X3A.size(); iq++) {
                    for(int iy = 0; iy < X2A.size(); iy++) {
                        for(int iqt = 0; iqt < X1A.size(); iqt++) {
                            std::cout << X3A[iq] << "\t" << X2A[iy] << "\t" << X1A[iqt] << "\t";
                            if(fileType == 0) {
                                std::cout << YAS[iq*X1A.size()*X2A.size()+iy*X1A.size()+iqt] << "\t";
                                std::cout << YAA[iq*X1A.size()*X2A.size()+iy*X1A.size()+iqt] << "\t";
                                std::cout << YASD[iq*X1A.size()*X2A.size()+iy*X1A.size()+iqt]<< "\t";
                                std::cout << YAAD[iq*X1A.size()*X2A.size()+iy*X1A.size()+iqt] << std::endl;
                            } else {
                                std::cout << YAY[0][iq*X1A.size()*X2A.size()+iy*X1A.size()+iqt] << "\t";
                                std::cout << YAY[1][iq*X1A.size()*X2A.size()+iy*X1A.size()+iqt] << "\t";
                                std::cout << YAY[2][iq*X1A.size()*X2A.size()+iy*X1A.size()+iqt] << "\t";
                                std::cout << YAY[3][iq*X1A.size()*X2A.size()+iy*X1A.size()+iqt] << "\t";
                                std::cout << YAY[4][iq*X1A.size()*X2A.size()+iy*X1A.size()+iqt] << "\t";
                                std::cout << YAY[5][iq*X1A.size()*X2A.size()+iy*X1A.size()+iqt] << "\t";
                                std::cout << YAY[6][iq*X1A.size()*X2A.size()+iy*X1A.size()+iqt] << std::endl;
                            }
                        }
                    }
                }
            }


        private:
            std::vector<double> X1Y, X2Y, X3Y, X1A, X2A, X3A;
            std::vector<double> YAS, YAA, YASD, YAAD;
            std::vector<double> YAY[7];
            bool YOneSide;
    };

#endif
