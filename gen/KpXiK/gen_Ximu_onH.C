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
#include"helper.hh"

#include"../include/NuclearMass.hh"
#include"../include/HadronMass.hh"

static const double Rad2Deg = 180./TMath::Pi();
double max_cs;
bool gendSdO(double cost, TF1* dcs, TRandom3* rand);

void gen_Ximu_onH()
{
  gROOT->SetStyle("MyStyle");

  TFile *f = new TFile("rootfile/output_Ximu_onH.root","RECREATE");
  HB1(0, "cost_cm", 100,-1,1);

  double cost_cm;
  double theta_XiK[2], theta_munu[2];
  double p_XiK_abs[2], p_munu_abs[2];
  double p_XiK[2][3];
  double p_munu[2][3];
  double mm_h, mm_c, be_sigmam, be_lambda;
  double& pSks      = p_munu_abs[0];
  double& theta_kpi = theta_munu[0];
  TTree *tree = new TTree("tree", "tree");
  tree->Branch("cost_cm",  &cost_cm,     "cost_cm/D");
  tree->Branch("theta_XiK", theta_XiK,   "theta_XiK[2]/D");
  tree->Branch("p_XiK_abs", p_XiK_abs,   "p_XiK_abs[2]/D");
  tree->Branch("p_XiK1",    p_XiK[0],    "p_XiK1[3]/D");
  tree->Branch("p_XiK2",    p_XiK[1],    "p_XiK2[3]/D");

  tree->Branch("theta_munu", theta_munu,   "theta_munu[2]/D");
  tree->Branch("p_munu_abs", p_munu_abs,   "p_munu_abs[2]/D");
  tree->Branch("p_munu1",    p_munu[0],    "p_munu1[3]/D");
  tree->Branch("p_munu2",    p_munu[1],    "p_munu2[3]/D");

  tree->Branch("mm_h",     &mm_h,     "mm_h/D");
  tree->Branch("mm_c",     &mm_c,     "mm_c/D");
  tree->Branch("be_sigmam",&be_sigmam,"be_sigmam/D");
  tree->Branch("be_lambda",&be_lambda,"be_lambda/D");

  tree->Branch("pSks",     &pSks,     "pSks/D");
  tree->Branch("theta_kpi",&theta_kpi,"theta_kpi/D");

  // Beam
  double m_pi= HadronMass::m_pi/1000.;
  double m_k = HadronMass::m_K/1000.;

  // Target
  double m_p    = HadronMass::m_proton/1000.;
  double m_c12  = NuclMass::C12/1000.;
  double m_b11  = NuclMass::B11/1000.;
  double m_be11 = NuclMass::Be11/1000.;

  // Strangeness
  double m_lambda = HadronMass::m_lambda/1000.;
  double m_sigmam = HadronMass::m_sigmam/1000.;

  // K-p -> Xi- K+
  double m_kk[] = {
    HadronMass::m_xim/1000.,
    HadronMass::m_K/1000.
  };

  // K+ -> mu+ nu
  double m_decay[] = {
    LeptonMass::m_mu/1000.,
    0.
  };

  // CM uniform
  max_cs = 1;

  TRandom3 rand;
  rand.SetSeed(0);
  //  for(int i = 0; i<10000000; ++i){
  for(int i = 0; i<100000; ++i){
    // beam
    double dp = rand.Gaus(0, 0.018);
    
    double p_k = 1800/1000.+dp;
    double e_k = sqrt(m_k*m_k + p_k*p_k);
    TLorentzVector lv_k(0, 0, p_k, e_k);

    double e_tgt = m_p;
    TLorentzVector lv_tgt(0, 0, 0, e_tgt);

    TLorentzVector lv_init = lv_k + lv_tgt;
    TVector3 vect_beta = lv_init.BoostVector();
    
    // Kpi rection of K-p -> Xi K+
    TGenPhaseSpace kk;
    kk.SetDecay(lv_init, 2, m_kk);
    double maxw = kk.GetWtMax();
    double pb = 0, weight = 0;
    do{
      pb = rand.Uniform(maxw);
      weight = kk.Generate();
    }while(weight < pb);

    TLorentzVector *lv_xim  = kk.GetDecay(0);
    TLorentzVector *lv_kp   = kk.GetDecay(1);
    lv_kp->Boost(-vect_beta);
    lv_xim->Boost(-vect_beta);
    cost_cm = cos(lv_kp->Theta());
    //    if(!gendSdO(cost_cm, fdcs, &rand)) continue;

    HF1(0, cost_cm);

    lv_xim->Boost(vect_beta);
    lv_kp->Boost(vect_beta);

    theta_XiK[0] = lv_xim->Theta()*Rad2Deg;
    p_XiK_abs[0] = lv_xim->P();
    p_XiK[0][0]  = lv_xim->Px();
    p_XiK[0][1]  = lv_xim->Py();
    p_XiK[0][2]  = lv_xim->Pz();

    theta_XiK[1] = lv_kp->Theta()*Rad2Deg;
    p_XiK_abs[1] = lv_kp->P();
    p_XiK[1][0]  = lv_kp->Px();
    p_XiK[1][1]  = lv_kp->Py();
    p_XiK[1][2]  = lv_kp->Pz();

    // Phase space of Sigma+ -> n pi+
    TGenPhaseSpace decay;
    decay.SetDecay(*lv_kp, 2, m_decay);
    maxw = decay.GetWtMax();
    pb = 0, weight = 0;
    do{
      pb = rand.Uniform(maxw);
      weight = decay.Generate();
    }while(weight < pb);

    TLorentzVector *lv_munu[2];
    for(int p = 0; p<2; ++p){
      lv_munu[p] = decay.GetDecay(p);
      
      theta_munu[p] = lv_munu[p]->Theta()*Rad2Deg;
      p_munu_abs[p] = lv_munu[p]->P();
      p_munu[p][0]  = lv_munu[p]->Px();
      p_munu[p][1]  = lv_munu[p]->Py();
      p_munu[p][2]  = lv_munu[p]->Pz();
    }// for(p)

    // missig mass
    double e_tgt_h = m_p;
    TLorentzVector lv_tgt_h(0, 0, 0, e_tgt_h);
    
    double e_tgt_c12 = m_c12;
    TLorentzVector lv_tgt_c12(0, 0, 0, e_tgt_c12);

    TLorentzVector lv_prim_H = lv_k + lv_tgt;
    TLorentzVector lv_prim_C = lv_k + lv_tgt_c12;

    double e_virtual_pi = sqrt(m_pi*m_pi + p_munu_abs[0]*p_munu_abs[0]);
    TLorentzVector lv_virtual_pi(p_munu[0][0], p_munu[0][1], p_munu[0][2], e_virtual_pi);
    
    TLorentzVector lv_prod_H = lv_prim_H - lv_virtual_pi;
    TLorentzVector lv_prod_C = lv_prim_C - lv_virtual_pi;

    mm_h = lv_prod_H.M();
    mm_c = lv_prod_C.M();

    be_sigmam = mm_c - (m_b11  + m_sigmam);
    be_lambda = mm_c - (m_be11 + m_lambda);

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
