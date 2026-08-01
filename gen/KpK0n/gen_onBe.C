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
#include"elemKpK0n.C"

#include"/home/had/rhonda/public/prog/root/macros/helper.hh"

static const double Rad2Deg = 180./TMath::Pi();
double max_cs;
bool gendSdO(double cost, TF1* dcs, TRandom3* rand);

//const int kNumLoop = 400000; // 100bg
//const int kNumLoop = 560000; // 140bg
//const int kNumLoop = 640000; // 160bg
//const int kNumLoop = 800000; // 200bg
const int kNumLoop = 4*560000; // 560bg
//const int kNumLoop = 2800000; // 700bg
//const int kNumLoop = 4000000; // 1000bg
//const int kNumLoop = 7000000; // 1750bg

void gen_onBe()
{
  gROOT->SetStyle("MyStyle");

  TFile *f = new TFile("rootfile/output_k0n_onBe-15GeV-gb560.root","RECREATE");
  HB1(0, "cost_cm", 100,-1,1);
  HB1(1, "theta", 100,0,90);
  HB1(2, "p_k0", 2000,0,2.000);
  HB1(3, "mtgt", 2000,0,2.000);
  HB1(4, "theta_pi", 100,0,90);
  HB1(5, "p_pi", 2000,0,2000);
  HB1(6, "cost_cm_pi", 100,-1,1);

  double cost_cm, cost_cm_pi;
  double theta_k0, theta_pi[2];
  double p_k0_abs, p_pi_abs[2], p_n_abs;
  double p_k0[3];
  double p_pi[2][3];
  double mm_h, mm_be, be_sigmam, be_lambda;
  double mm_bek0, be_li9;
  double& pSks      = p_pi_abs[0];
  double& theta_kpi = theta_pi[0];
  TTree *tree = new TTree("tree", "tree");
  tree->Branch("cost_cm",  &cost_cm,  "cost_cm/D");
  tree->Branch("theta_k0", &theta_k0, "theta_k0/D");
  tree->Branch("p_k0_abs", &p_k0_abs, "p_k0_abs/D");
  tree->Branch("p_k0",      p_k0,     "p_k0[3]/D");
  tree->Branch("theta_pi", theta_pi,  "theta_pi[2]/D");
  tree->Branch("p_pi_abs", p_pi_abs,  "p_pi_abs[2]/D");
  tree->Branch("p_pi1",    p_pi[0],   "p_pi1[3]/D");
  tree->Branch("p_pi2",    p_pi[1],   "p_pi2[3]/D");
  tree->Branch("p_n_abs",  &p_n_abs,  "p_n_abs/D");
  tree->Branch("mm_h",     &mm_h,     "mm_h/D");
  tree->Branch("mm_be",    &mm_be,    "mm_be/D");
  tree->Branch("mm_bek0",  &mm_bek0,  "mm_bek0/D");
  tree->Branch("be_sigmam",&be_sigmam,"be_sigmam/D");
  tree->Branch("be_lambda",&be_lambda,"be_lambda/D");
  tree->Branch("be_li9",   &be_li9,   "be_li9/D");
  tree->Branch("pSks",     &pSks,     "pSks/D");
  tree->Branch("theta_kpi",&theta_kpi,"theta_kpi/D");

  // Beam
  double m_k = HadronMass::m_K/1000.;
  double p_k = 1500/1000.;
  double e_k = sqrt(m_k*m_k + p_k*p_k);
  TLorentzVector lv_k(0, 0, p_k, e_k);

  // Target
  double m_p    = HadronMass::m_proton/1000.;
  double m_be9  = NuclMass::Be9/1000.;
  double m_li9  = NuclMass::Li9/1000.;
  double m_li8  = NuclMass::Li8/1000.;
  double m_he8  = NuclMass::He8/1000.;

  // Fermi motion
  double pf_mean  = 163/1000.;
  double pf_sigma = 50/1000.;

  // Strangeness
  double m_lambda = HadronMass::m_lambda/1000.;
  double m_sigmam = HadronMass::m_sigmam/1000.;

  // K-p -> K0n
  double m_scx[] = {
    HadronMass::m_neutron/1000.,
    HadronMass::m_K0/1000.
  };

  // K0 -> pi+ pi-
  double m_decay[] = {
    HadronMass::m_pi/1000.,
    HadronMass::m_pi/1000.
  };

  // Differential cross section of K-p -> K0n
  TF1 *fdcs = new TF1("dcs", userLegendre, -1, 1, 0);
  max_cs = fdcs->Eval(-1.);

  TRandom3 rand;
  rand.SetSeed(0);
  for(int i = 0; i<kNumLoop; ){
  //  for(int i = 0; i<100000000; ){
  //  for(int i = 0; i<10000000/15; ){
    double abs_pf = rand.Gaus(pf_mean, pf_sigma);
    if(abs_pf < 0) abs_pf = 0;
    //    double abs_pf = 0;

    double m_spec = m_li8;
    //    double m_spec = m_be9-m_p;
    double mtgt2 = (m_be9 - sqrt(abs_pf*abs_pf + m_spec*m_spec))*(m_be9 - sqrt(abs_pf*abs_pf + m_spec*m_spec)) - abs_pf*abs_pf;
    HF1(3, sqrt(mtgt2));
    
    double e_tgt = sqrt(mtgt2 + abs_pf*abs_pf);
    TLorentzVector lv_tgt(0, 0, abs_pf, e_tgt);

    double cos_theta = rand.Uniform(0,1);
    double theta     = acos(cos_theta);
    double phi       = rand.Uniform(0,360);
    lv_tgt.RotateY(theta);
    lv_tgt.RotateZ(phi);

    TLorentzVector lv_init = lv_k + lv_tgt;
    TVector3 vect_beta = lv_init.BoostVector();
    
    // Phase space of K-p -> K0n
    TGenPhaseSpace scx;
    scx.SetDecay(lv_init, 2, m_scx);
    double maxw = scx.GetWtMax();
    double pb = 0, weight = 0;
    do{
      pb = rand.Uniform(maxw);
      weight = scx.Generate();
    }while(weight < pb);

    TLorentzVector *lv_n  = scx.GetDecay(0);
    TLorentzVector *lv_k0 = scx.GetDecay(1);
    lv_k0->Boost(-vect_beta);
    lv_n->Boost(-vect_beta);
    cost_cm = cos(lv_k0->Theta());
    if(!gendSdO(cost_cm, fdcs, &rand)) continue;
    ++i;

    HF1(0, cost_cm);

    lv_n->Boost(vect_beta);
    lv_k0->Boost(vect_beta);
    theta_k0 = lv_k0->Theta()*Rad2Deg;
    p_n_abs  = lv_n->P();
    p_k0_abs = lv_k0->P();
    p_k0[0]  = lv_k0->Px();
    p_k0[1]  = lv_k0->Py();
    p_k0[2]  = lv_k0->Pz();
    HF1(1, theta_k0);
    HF1(2, p_k0_abs);

    // Phase space of K-p -> K0n
    TGenPhaseSpace decay;
    TVector3 vect_beta_k0 = lv_k0->BoostVector();
    decay.SetDecay(*lv_k0, 2, m_decay);
    maxw = decay.GetWtMax();
    pb = 0, weight = 0;
    do{
      pb = rand.Uniform(maxw);
      weight = decay.Generate();
    }while(weight < pb);

    TLorentzVector *lv_pi[2];
    for(int p = 0; p<2; ++p){
      lv_pi[p] = decay.GetDecay(p);
      lv_pi[p]->Boost(-vect_beta_k0);
      lv_pi[p]->Boost(vect_beta_k0);
      
      theta_pi[p] = lv_pi[p]->Theta()*Rad2Deg;
      p_pi_abs[p] = lv_pi[p]->P();
      p_pi[p][0]  = lv_pi[p]->Px();
      p_pi[p][1]  = lv_pi[p]->Py();
      p_pi[p][2]  = lv_pi[p]->Pz();
      if(p == 0){
	cost_cm_pi = cos(lv_pi[p]->Theta());
	HF1(4, theta_pi[p]);
	HF1(5, p_pi_abs[p]);
	HF1(6, cost_cm_pi);
      }

      // missig mass
    }// for(p)

    double e_tgt_h   = m_p;
    TLorentzVector lv_tgt_h(0, 0, 0, e_tgt_h);

    double e_tgt_be9 = m_be9;
    TLorentzVector lv_tgt_be9(0, 0, 0, e_tgt_be9);

    TLorentzVector lv_prim_H    = lv_k + lv_tgt_h;
    TLorentzVector lv_prim_Be   = lv_k + lv_tgt_be9;
    TLorentzVector lv_prod_H    = lv_prim_H  - *lv_pi[0];
    TLorentzVector lv_prod_Be   = lv_prim_Be - *lv_pi[0];
    TLorentzVector lv_prod_BeK0 = lv_prim_Be - *lv_k0;

    mm_h    = lv_prod_H.Mag();
    mm_be   = lv_prod_Be.Mag();
    mm_bek0 = lv_prod_BeK0.Mag();

    be_sigmam = mm_be - (m_li8  + m_sigmam);
    be_lambda = mm_be - (m_he8 + m_lambda);
    be_li9    = mm_bek0 - m_li9;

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
