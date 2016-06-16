#ifndef SETTINGS_H
#define SETTINGS_H

#include <string>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include "Log.hh"

class Settings {
    public:
        // Constructor
        Settings(std::ifstream &in, LOGGER::teestream &out);
        // Setters
        void SetDefaults();
        inline void SetBeam(std::string line){beam = atoi(line.c_str());};
        inline void SetFractN(std::string line){fractN = atof(line.c_str());};
        inline void SetKinCorr(std::string line){kinCorr = atoi(line.c_str());};
        inline void SetResumType(std::string line){resumType = atoi(line.c_str());};
        inline void SetECM(std::string line){ECM = atof(line.c_str());};
        inline void SetLTO(std::string line){LTO = atoi(line.c_str());};
        inline void SetFast(std::string line){iFast = atoi(line.c_str());};
        inline void SetFast(int fast){iFast = fast;};
        void SetMass(std::string line, int PID);
        inline void SetProcess(std::string line){process = line;};
        inline void SetPDF(std::string line){iPDF = atoi(line.c_str());};
        inline void SetPion(std::string line){iPion = atoi(line.c_str());};
        inline void SetRunMass(std::string line){iRunMass = atoi(line.c_str());};
        inline void SetModel(std::string line){iModel = atoi(line.c_str());};
        inline void SetNonPert(std::string line){iNonPert = atoi(line.c_str());};
        inline void SetCFlags(std::string line){iCFlags = atoi(line.c_str());};
        inline void SetA(std::string line){A = atoi(line.c_str());};
        inline void SetB(std::string line){B = atoi(line.c_str());};
        inline void SetC(std::string line){C = atoi(line.c_str());};
        inline void SetFSR(std::string line){iFSR = atoi(line.c_str());};
        inline void SetR(std::string line){R = atof(line.c_str());};
        inline void SetQ0(std::string line){Q0 = atof(line.c_str());};
        inline void SetNGAG(std::string line){ngag = atoi(line.c_str());};
        inline void SetPDFFile(std::string line){pdfFile = line;};
        inline void SetBMax(std::string line){bMax = atof(line.c_str());};
        inline void SetProc(std::string line){iProc = atoi(line.c_str());};
        void SetGrid(std::string line, int type);
        void SetG(std::string line, int type);
        void SetMin(std::string line, int type);
        void SetMax(std::string line, int type);
        void SetStep(std::string line, int type);

        // Getters
        int GetPDF(){return iPDF;};
        std::string GetPDFName(){return pdfFile;};
        std::string GetQGrid(){return QGrid;};
        std::string GetQtGrid(){return QtGrid;};
        std::string GetYGrid(){return YGrid;};
        std::string GetY2Grid(){return Y2Grid;};
        std::string GetProcess(){return process;};
        double GetMW(){return mw;};
        double GetMZ(){return mz;};
        double GetMT(){return mt;};
        int GetQMin(){return Q[0];};
        int GetQMax(){return Q[1];};
        int GetQStep(){return Q[2];};
        int GetQtMin(){return Qt[0];};
        int GetQtMax(){return Qt[1];};
        int GetQtStep(){return Qt[2];};
        int GetYMin(){return Y[0];};
        int GetYMax(){return Y[1];};
        int GetYStep(){return Y[2];};
        int GetY2Min(){return Y2[0];};
        int GetY2Max(){return Y2[1];};
        int GetY2Step(){return Y2[2];};
        int GetLTO(){return LTO;};
        int GetBeam(){return beam;};
        int GetKinCorr(){return kinCorr;};
        int GetResumType(){return resumType;};
        int GetFast(){return iFast;};
        int GetNonPert(){return iNonPert;};
        int GetCFlags(){return iCFlags;};
        int GetA(){return A;};
        int GetB(){return B;};
        int GetC(){return C;};
        int GetProc(){return iProc;};
        int GetFSR(){return iFSR;};
        int GetNgag(){return ngag;};
        double GetFractN(){return fractN;};
        double GetECM(){return ECM;};
        double GetR(){return R;};
        double GetBMax(){return bMax;};
        double GetQ0(){return Q0;};
        double GetG(int i){return g[i];};
        double GetM(int i);

    private:
        int beam, kinCorr, resumType, LTO, iFast, iMass, iPDF, iPion, iRunMass, iModel;
        int iNonPert, iCFlags, A, B, C, iProc, Q[3], Qt[3], iFSR;
        int Y[3], Y2[3], ngag;
        double fractN, ECM, R, bMax, g[3], Q0;
        double mu, md, mc, ms, mb, mt, mw, mz, mh, ma;
        std::string process, pdfFile, QGrid, QtGrid, YGrid, Y2Grid; 
};

#endif
