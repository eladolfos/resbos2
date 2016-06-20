#include "Root.hh"
#include "Error.hh"

namespace ROOT {

TFile * initROOT(std::string filename, Settings * settings) {
  TFile *f = new TFile(TString(filename), "RECREATE");
  TTree *t;

  std::string output = settings -> output;

  if(output == "ROOTNT1") {
    t = new TTree("h10", "ResBos Output Variables");
    double px1, py1, pz1, E1, px2, py2, pz2, E2;
    double pxB, pyB, pzB, EB, WT00;

    t -> Branch("px1", &px1);
    t -> Branch("py1", &py1);
    t -> Branch("pz1", &pz1);
    t -> Branch("E1", &E1);
    t -> Branch("px2", &px2);
    t -> Branch("py2", &py2);
    t -> Branch("pz2", &pz2);
    t -> Branch("E2", &E2);
    t -> Branch("pxB", &pxB);
    t -> Branch("pyB", &pyB);
    t -> Branch("pzB", &pzB);
    t -> Branch("EB", &EB);
    t -> Branch("WT00", &WT00);
  } else if(output == "ROOTNT2") {
//    t = new TTree("h11", "ResBos Output Variables");
    double pT_d1, pT_d2, y_d1, y_d2, pT_B, y_B, M_B, D_phi;
    double cos_the_, phi_sta, DelR34, WT00, phi_star;

    t -> Branch("pT_d1", &pT_d1);
    t -> Branch("pT_d2", &pT_d2);
    t -> Branch("y_d1", &y_d1);
    t -> Branch("y_d2", &y_d2);
    t -> Branch("pT_B", &pT_B);
    t -> Branch("y_B", &y_B);
    t -> Branch("M_B", &M_B);
    t -> Branch("D_phi", &D_phi);
    t -> Branch("cos_the_", &cos_the_);
    t -> Branch("phi_sta", &phi_sta);
    t -> Branch("DelR34", &DelR34);
    t -> Branch("phi_star", &phi_star);
    t -> Branch("WT00", &WT00);
  } else if(output == "LHEF") {
    t = new TTree("LHEF", "LHEF");
  } else {
      error("Invalid output format", 6);
  }

//  delete t;

  return f;
}

void addData(TFile *f, Process *process, Settings *settings) {
  TTree *t = new TTree("h10", "ResBos Output Variables");

  /*if(output == "ROOTNT1")
  {
    Double_t px1, py1, pz1, E1, px2, py2, pz2, E2;
    Double_t pxB, pyB, pzB, EB, WT00;

    px1 = process -> px1;
    px2 = process -> px2;
    pxB = process -> pxB;
    py1 = process -> py1;
    py2 = process -> py2;
    pyB = process -> pyB;
    pz1 = process -> pz1;
    pz2 = process -> pz2;
    pzB = process -> pzB;
    E1 = prcoess -> E1;
    E2 = process -> E2;
    EB = process -> EB;
    WT00 = process -> Weight;
  }
  else if(output == "ROOTNT2")
  {
    Double_t pT_d1, pT_d2, y_d1, y_d2, pT_B, y_B, M_B, D_phi;
    Double_t cos_the_, phi_sta, DelR34, WT00, phi_star;

    pT_d1 = TMath::Sqrt(TMath::Pow(process -> px1,2)+TMath::Pow(process -> py1,2));
    pT_d2 = TMath::Sqrt(TMath::Pow(process -> px2,2)+TMath::Pow(process -> py2,2));
    p_B = TMath::Sqrt(TMath::Pow(process -> pxB,2)+TMath::Pow(process -> pyB,2));

  }*/

  t -> Fill();
 
  delete t;
  
  return;
}

void closeROOT(TFile * f) {
  f -> Write();
  f -> Close();

  return;
}

}
