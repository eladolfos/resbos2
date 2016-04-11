#ifndef SETTINGS_H
  #define SETTINGS_H

#include <iostream>
#include <fstream>
#include <cstdlib>
#include <algorithm>

#include "error.h"

class Settings
{
  public:   
    // Vegas Parameters:
    int iVegout, iGen, itmax1, ncall1, itmax2, ncall2, iSeed, y_alph;
    
    // Cuts:
    double pteCut, yeCut, delrCut, ptnCut, ynCut, ym12Min, ym12Max, qtMin, qtMax;
    double ywlCut, ywuCut, tmMin, tmMax, etMin, cutM45, aCut;

    // Input/Output:
    int iYPiece, iWgt, iKFacP, iKFacY, iYGrid, iMatchOut, iProc, errorset;
    std::string wGrid, yGrid, output, boson, hDecayMode, pdf;
    bool iWriteOut, unWgtFlag;

    // Process Specific:
    int njet, iApprox, iResonance, nf, itScale, iStr, iW, iBeam, iSub, iHQApprox, decay;
    int LTOpt, iResScheme, iLV, iSet, iNonpert, iFlag_C3, KinCorr;
    int nSudAB, nWilC, nSudA, nSudB, iSud, NPart, iOneQ;
    double energy, xmwIn, gamwIn, xmass[100], wgtFactor, yM1, yM2, jetSmRange;
    double yLumi, xMTop, xMHiggs, qtVsep;
    double C1, C2, C3, C4, xMWGrid, xMZGrid, h1L;
    double qTMin, qTMax, YBMax, QMin, QMax, qTMXY;
    bool iHadronize, charmOnly, bottomOnly, smearing;

    int itmx, nevent;
    double ptmin, etotmn, etamax, etasep;

    double sw2Eff, iFlav;

    void initialize(std::string filename);

  private:
    void GetNextLine(std::ifstream& file, std::string& line);
    void ParseLine(std::string& line);
    void SetDefaults();
};

#endif 
