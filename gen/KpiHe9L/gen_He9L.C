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
//#include"elemKpK0n.C"

#include"/home/had/rhonda/public/prog/root/macros/helper.hh"

static const double Rad2Deg = 180./TMath::Pi();
double max_cs;
bool gendSdO(double cost, TF1* dcs, TRandom3* rand);

void gen_He9L()
{
  gROOT->SetStyle("MyStyle");

  TFile *f = new TFile("rootfile/output_he9-15GeV.root","RECREATE");
  HB1(0, "cost_cm", 100,-1,1);
  HB1(1, "theta", 100,0,90);
  HB1(2, "p_k0", 2000,0,2000);
  HB1(3, "mtgt", 2000,0,2000);
  HB1(4, "theta_pi", 100,0,90);
  HB1(5, "p_pi", 2000,0,2000);
  HB1(6, "cost_cm_pi", 100,-1,1);

  double cost_cm;
  double theta_meson;
  double p_meson_abs, p_nucl_abs;
  double p_meson[3];
  double mm_h, mm_be, be_sigmam, be_lambda;
  double& pSks      = p_meson_abs;
  double& theta_kpi = theta_meson;
  TTree *tree = new TTree("tree", "tree");
  tree->Branch("cost_cm",  &cost_cm,  "cost_cm/D");
  //  tree->Branch("cost_cm_pi", &cost_cm_pi,  "cost_cm_pi/D");
  tree->Branch("theta_pi", &theta_meson, "theta_pi/D");
  tree->Branch("p_pi_abs", &p_meson_abs, "p_pi_abs/D");
  tree->Branch("p_pi",      p_meson,     "p_pi[3]/D");
  //  tree->Branch("theta_pi", theta_pi,  "theta_pi[2]/D");
  //  tree->Branch("p_pi_abs", p_pi_abs,  "p_pi_abs[2]/D");
  //  tree->Branch("p_pi1",    p_pi[0],   "p_pi1[3]/D");
  //  tree->Branch("p_pi2",    p_pi[1],   "p_pi2[3]/D");
  //  tree->Branch("p_b12_abs",&p_b12_abs,"p_b12_abs/D");
  tree->Branch("mm_h",     &mm_h,     "mm_h/D");
  tree->Branch("mm_be",     &mm_be,   "mm_be/D");
  tree->Branch("be_sigmam",&be_sigmam,"be_sigmam/D");
  tree->Branch("be_lambda",&be_lambda,"be_lambda/D");
  tree->Branch("pSks",     &pSks,     "pSks/D");
  tree->Branch("theta_kpi",&theta_kpi,"theta_kpi/D");

  // Beam
  double m_k = HadronMass::m_K/1000.;
  double p_k = 1500/1000.;
  double e_k = sqrt(m_k*m_k + p_k*p_k);
  TLorentzVector lv_k(0, 0, p_k, e_k);

  // Target
  double m_be9  = NuclMass::Be9/1000.;
  double m_li9  = NuclMass::Li9/1000.;
  double m_li8  = NuclMass::Li8/1000.;
  double m_he8  = NuclMass::He8/1000.;

  // Strangeness
  double m_lambda = HadronMass::m_lambda/1000.;
  double m_sigmam = HadronMass::m_sigmam/1000.;
  double b_lambda = -9/1000.;  // B_Lambda = -9 MeV

  // K- Be9 -> pi+ He9L
  double m_dcx[] = {
    m_he8 + m_lambda + b_lambda, 
    HadronMass::m_pi/1000.
  };

  // K0 -> pi+ pi-
  // double m_decay[] = {
  //   HadronMass::m_pi/1000.,
  //   HadronMass::m_pi/1000.
  // };

  // Differential cross section of K-p -> K0n
  //  TF1 *fdcs = new TF1("dcs", userLegendre, -1, 1, 0);
  //  max_cs = fdcs->Eval(1);

  TRandom3 rand;
  rand.SetSeed(0);
  //  for(int i = 0; i<10000000; ++i){
  for(int i = 0; i<100000; ++i){
    double e_tgt = m_be9;
    TLorentzVector lv_tgt(0, 0, 0, e_tgt);

    TLorentzVector lv_init = lv_k + lv_tgt;
    TVector3 vect_beta = lv_init.BoostVector();
    
    // Phase space of K-Be9 -> pi+He9L
    TGenPhaseSpace dcx;
    dcx.SetDecay(lv_init, 2, m_dcx);
    double maxw = dcx.GetWtMax();
    double pb = 0, weight = 0;
    do{
      pb = rand.Uniform(maxw);
      weight = dcx.Generate();
    }while(weight < pb);

    TLorentzVector *lv_nucl  = dcx.GetDecay(0);
    TLorentzVector *lv_meson = dcx.GetDecay(1);
    lv_meson->Boost(-vect_beta);
    lv_nucl->Boost(-vect_beta);
    cost_cm = cos(lv_meson->Theta());
    //    if(!gendSdO(cost_cm, fdcs, &rand)) continue;

    HF1(0, cost_cm);

    lv_nucl->Boost(vect_beta);
    lv_meson->Boost(vect_beta);
    theta_meson = lv_meson->Theta()*Rad2Deg;
    p_nucl_abs  = lv_nucl->P();
    p_meson_abs = lv_meson->P();
    p_meson[0]  = lv_meson->Px();
    p_meson[1]  = lv_meson->Py();
    p_meson[2]  = lv_meson->Pz();
    HF1(1, theta_meson);
    HF1(2, p_meson_abs*1000);

    // Phase space of K- -> 2pi
    // TGenPhaseSpace decay;
    // TVector3 vect_beta_k0 = lv_meson->BoostVector();
    // if(!decay.SetDecay(*lv_meson, 2, m_decay)) continue;
    // maxw = decay.GetWtMax();
    // pb = 0, weight = 0;
    // do{
    //   pb = rand.Uniform(maxw);
    //   weight = decay.Generate();
    // }while(weight < pb);

    // TLorentzVector *lv_pi[2];
    // for(int p = 0; p<2; ++p){
    //   lv_pi[p] = decay.GetDecay(p);
      
    //   theta_pi[p] = lv_pi[p]->Theta()*Rad2Deg;
    //   p_pi_abs[p] = lv_pi[p]->P();
    //   p_pi[p][0]  = lv_pi[p]->Px();
    //   p_pi[p][1]  = lv_pi[p]->Py();
    //   p_pi[p][2]  = lv_pi[p]->Pz();
    //   if(p == 0){
    // 	lv_pi[p]->Boost(-vect_beta_k0);
    // 	cost_cm_pi = cos(lv_pi[p]->Theta());
    // 	lv_pi[p]->Boost(vect_beta_k0);
    // 	HF1(4, theta_pi[p]);
    // 	HF1(5, p_pi_abs[p]);
    // 	HF1(6, cost_cm_pi);
    //   }

    //   // missig mass
    // }// for(p)

    double e_tgt_be9 = m_be9;
    TLorentzVector lv_tgt_be9(0, 0, 0, e_tgt_be9);

    TLorentzVector lv_prim_H  = lv_k + lv_tgt;
    TLorentzVector lv_prim_Be = lv_k + lv_tgt_be9;
    TLorentzVector lv_prod_H  = lv_prim_H  - *lv_meson;
    TLorentzVector lv_prod_Be = lv_prim_Be - *lv_meson;

    mm_h = lv_prod_H.Mag();
    mm_be = lv_prod_Be.Mag();

    be_sigmam = mm_be - (m_li8  + m_sigmam);
    be_lambda = mm_be - (m_he8 + m_lambda);

    tree->Fill();
  }
  
  f->Write();
  f->Close();

}

bool gendSdO(double cost, TF1* dcs, TRandom3* rand)
{
  //  double val_cs = dcs->Eval(cost);
  //  double val_rand = rand->Uniform(0, max_cs);
  //  return ((val_rand < val_cs)? true : false);
  return 1;
}
