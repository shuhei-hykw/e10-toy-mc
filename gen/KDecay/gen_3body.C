
#include<cmath>

#include"TColor.h"
#include"TF1.h"
#include"TFile.h"
#include"TTree.h"
#include"TVector3.h"
#include"TLorentzVector.h"
#include"TRandom.h"
#include"TRandom3.h"
#include"TGenPhaseSpace.h"

#include"TROOT.h"
#include"TMath.h"
#include"TLegend.h"
#include"TLegendEntry.h"
#include"Math/IFunction.h"
#include"Math/SpecFuncMathMore.h"
#include"TSystem.h"
//#include"helper.hh"

#include"../include/NuclearMass.hh"
#include"../include/HadronMass.hh"

#include"/home/had/rhonda/public/prog/root/macros/helper.hh"

static const double Rad2Deg = 180./TMath::Pi();
double max_cs;
bool gendSdO(double cost, TF1* dcs, TRandom3* rand);

void gen_3body()
{
  gROOT->SetStyle("MyStyle");

  TFile *f = new TFile("rootfile/output_K-3body.root","RECREATE");
  double theta_pi[3];
  double p_pi_abs[3];
  double p_pi[3][3];
  double mm_h, mm_c, be_sigmam, be_lambda;
  double& pSks      = p_pi_abs[0];
  double& theta_kpi = theta_pi[0];
  TTree *tree = new TTree("tree", "tree");
  tree->Branch("theta_pi", theta_pi,  "theta_pi[3]/D");
  tree->Branch("p_pi_abs", p_pi_abs,  "p_pi_abs[3]/D");
  tree->Branch("p_pi1",    p_pi[0],   "p_pi1[3]/D");
  tree->Branch("p_pi2",    p_pi[1],   "p_pi2[3]/D");
  tree->Branch("p_pi3",    p_pi[2],   "p_pi3[3]/D");
  tree->Branch("mm_h",     &mm_h,     "mm_h/D");
  tree->Branch("mm_c",     &mm_c,     "mm_c/D");
  tree->Branch("be_sigmam",&be_sigmam,"be_sigmam/D");
  tree->Branch("be_lambda",&be_lambda,"be_lambda/D");
  tree->Branch("pSks",     &pSks,     "pSks/D");
  tree->Branch("theta_kpi",&theta_kpi,"theta_kpi/D");

  // Beam
  double m_k = HadronMass::m_K/1000.;
  double p_k = 1800/1000.;
  double e_k = sqrt(m_k*m_k + p_k*p_k);
  TLorentzVector lv_k(0, 0, p_k, e_k);

  // Target
  double m_p    = HadronMass::m_proton/1000.;
  double m_c12  = NuclMass::C12/1000.;
  double m_b11  = NuclMass::B11/1000.;
  double m_be11 = NuclMass::Be11/1000.;

  // Strangeness
  double m_lambda = HadronMass::m_lambda/1000.;
  double m_sigmam = HadronMass::m_sigmam/1000.;

  // K- -> pi+ pi- pi-
  double m_decay[] = {
    HadronMass::m_pi/1000.,
    HadronMass::m_pi/1000.,
    HadronMass::m_pi/1000.
  };

  TRandom3 rand;
  rand.SetSeed(0);
  for(int i = 0; i<10000000; ++i){
  //  for(int i = 0; i<100000; ++i){
    // Phase space of K- -> 3pi
    TGenPhaseSpace decay;
    decay.SetDecay(lv_k, 3, m_decay);
    double maxw = decay.GetWtMax();
    double pb = 0, weight = 0;
    do{
      pb = rand.Uniform(maxw);
      weight = decay.Generate();
    }while(weight < pb);

    TLorentzVector *lv_pi[3];
    for(int p = 0; p<3; ++p){
      lv_pi[p] = decay.GetDecay(p);
      
      theta_pi[p] = lv_pi[p]->Theta()*Rad2Deg;
      p_pi_abs[p] = lv_pi[p]->P();
      p_pi[p][0]  = lv_pi[p]->Px();
      p_pi[p][1]  = lv_pi[p]->Py();
      p_pi[p][2]  = lv_pi[p]->Pz();
    }// for(p)

    // missig mass
    double e_tgt_h = m_p;
    TLorentzVector lv_tgt_h(0, 0, 0, e_tgt_h);

    double e_tgt_c12 = m_c12;
    TLorentzVector lv_tgt_c12(0, 0, 0, e_tgt_c12);

    TLorentzVector lv_prim_H = lv_k + lv_tgt_h;
    TLorentzVector lv_prim_C = lv_k + lv_tgt_c12;
    TLorentzVector lv_prod_H = lv_prim_H - *lv_pi[0];
    TLorentzVector lv_prod_C = lv_prim_C - *lv_pi[0];

    mm_h = 1000*lv_prod_H.Mag();
    mm_c = 1000*lv_prod_C.Mag();

    be_sigmam = 1000*(mm_c - (m_b11  + m_sigmam));
    be_lambda = 1000*(mm_c - (m_be11 + m_lambda));

    tree->Fill();
  }
  
  f->Write();
  f->Close();

}

bool gendSdO(double cost, TF1* dcs, TRandom3* rand)
{
  double val_cs = dcs->Eval(cost);
  double val_rand = rand->Uniform(0, max_cs);
  return ((val_rand < val_cs)? true : false);
}
