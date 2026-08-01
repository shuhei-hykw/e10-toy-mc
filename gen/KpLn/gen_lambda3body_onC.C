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

void gen_lambda3body_onC()
{
  gROOT->SetStyle("MyStyle");

  TFile *f = new TFile("rootfile/output_KpLn3body_onC.root","RECREATE");
  HB1(0, "cost_cm", 100,-1,1);
  HB1(1, "mtgt2",   2000, 1, 3);

  double cost_cm;
  double theta_Lpi[3], theta_ppi[2];
  double p_Lpi_abs[3], p_ppi_abs[2];
  double p_Lpi[3][3];
  double p_ppi[2][3];
  double mm_h, mm_c, be_sigmam, be_lambda;
  double& pSks      = p_Lpi_abs[2];
  double& theta_kpi = theta_Lpi[2];
  TTree *tree = new TTree("tree", "tree");
  tree->Branch("cost_cm",  &cost_cm,     "cost_cm/D");
  tree->Branch("theta_Lpi", theta_Lpi,   "theta_Lpi[3]/D");
  tree->Branch("p_Lpi_abs", p_Lpi_abs,   "p_Lpi_abs[3]/D");
  tree->Branch("p_Lpi1",    p_Lpi[0],    "p_Lpi1[3]/D");
  tree->Branch("p_Lpi2",    p_Lpi[1],    "p_Lpi2[3]/D");
  tree->Branch("p_Lpi3",    p_Lpi[2],    "p_Lpi3[3]/D");

  tree->Branch("theta_ppi", theta_ppi,   "theta_ppi[2]/D");
  tree->Branch("p_ppi_abs", p_ppi_abs,   "p_ppi_abs[2]/D");
  tree->Branch("p_ppi1",    p_ppi[0],    "p_ppi1[3]/D");
  tree->Branch("p_ppi2",    p_ppi[1],    "p_ppi2[3]/D");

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
  double m_n    = HadronMass::m_neutron/1000.;
  double m_c12  = NuclMass::C12/1000.;
  double m_b11  = NuclMass::B11/1000.;
  double m_be10 = NuclMass::Be10/1000.;
  double m_be11 = NuclMass::Be11/1000.;

  // Fermi motion
  double pf_mean  = 150/1000.;
  double pf_sigma = 50/1000.;

  // Strangeness (for missing mass, don't change them)
  double m_lambda = HadronMass::m_lambda/1000.;
  double m_sigmam = HadronMass::m_sigmam/1000.;

  // K-pp -> pi+Ln
  double m_kpi[] = {
    HadronMass::m_lambda/1000.,
    HadronMass::m_neutron/1000.,
    HadronMass::m_pi/1000.
  };

  // Lambda -> p pi-
  double m_decay[] = {
    HadronMass::m_proton/1000.,
    HadronMass::m_pi/1000.
  };

  // CM uniform
  max_cs = 1;

  TRandom3 rand;
  rand.SetSeed(0);
  for(int i = 0; i<100000; ++i){
    //  for(int i = 0; i<10000; ++i){

    double abs_pf = rand.Gaus(pf_mean, pf_sigma);
    if(abs_pf < 0) abs_pf = 0;

    //    double abs_pf = 0;
    double m_spec = m_c12 - 2*m_p;
    double mtgt2 = (m_c12 - sqrt(abs_pf*abs_pf + m_spec*m_spec))*(m_c12 - sqrt(abs_pf*abs_pf + m_spec*m_spec)) - abs_pf*abs_pf;
    HF1(1, sqrt(mtgt2));    
    
    double e_tgt = sqrt(mtgt2 + abs_pf*abs_pf);
    TLorentzVector lv_tgt(0, 0, abs_pf, e_tgt);

    double cos_theta = rand.Uniform(0,1);
    double theta     = acos(cos_theta);
    double phi       = rand.Uniform(0,360);
    lv_tgt.RotateY(theta);
    lv_tgt.RotateZ(phi);

    TLorentzVector lv_init = lv_k + lv_tgt;
    TVector3 vect_beta = lv_init.BoostVector();
    
    // Kpi rection of K-pp -> Lambda n pi+
    TGenPhaseSpace kpi;
    kpi.SetDecay(lv_init, 3, m_kpi);
    double maxw = kpi.GetWtMax();
    double pb = 0, weight = 0;
    do{
      pb = rand.Uniform(maxw);
      weight = kpi.Generate();
    }while(weight < pb);

    TLorentzVector *lv_lambda  = kpi.GetDecay(0);
    TLorentzVector *lv_neutron = kpi.GetDecay(1);
    TLorentzVector *lv_pip     = kpi.GetDecay(2);
    lv_pip->Boost(-vect_beta);
    lv_lambda->Boost(-vect_beta);
    cost_cm = cos(lv_pip->Theta());
    //    if(!gendSdO(cost_cm, fdcs, &rand)) continue;

    HF1(0, cost_cm);

    lv_lambda->Boost(vect_beta);
    lv_pip->Boost(vect_beta);

    theta_Lpi[0] = lv_lambda->Theta()*Rad2Deg;
    p_Lpi_abs[0] = lv_lambda->P();
    p_Lpi[0][0]  = lv_lambda->Px();
    p_Lpi[0][1]  = lv_lambda->Py();
    p_Lpi[0][2]  = lv_lambda->Pz();

    theta_Lpi[1] = lv_neutron->Theta()*Rad2Deg;
    p_Lpi_abs[1] = lv_neutron->P();
    p_Lpi[1][0]  = lv_neutron->Px();
    p_Lpi[1][1]  = lv_neutron->Py();
    p_Lpi[1][2]  = lv_neutron->Pz();

    theta_Lpi[2] = lv_pip->Theta()*Rad2Deg;
    p_Lpi_abs[2] = lv_pip->P();
    p_Lpi[2][0]  = lv_pip->Px();
    p_Lpi[2][1]  = lv_pip->Py();
    p_Lpi[2][2]  = lv_pip->Pz();

    // Phase space of Lambda -> p pi-
    TGenPhaseSpace decay;
    decay.SetDecay(*lv_lambda, 2, m_decay);
    maxw = decay.GetWtMax();
    pb = 0, weight = 0;
    do{
      pb = rand.Uniform(maxw);
      weight = decay.Generate();
    }while(weight < pb);

    TLorentzVector *lv_ppi[2];
    for(int p = 0; p<2; ++p){
      lv_ppi[p] = decay.GetDecay(p);
      
      theta_ppi[p] = lv_ppi[p]->Theta()*Rad2Deg;
      p_ppi_abs[p] = lv_ppi[p]->P();
      p_ppi[p][0]  = lv_ppi[p]->Px();
      p_ppi[p][1]  = lv_ppi[p]->Py();
      p_ppi[p][2]  = lv_ppi[p]->Pz();
    }// for(p)

    // missig mass
    double e_tgt_h = m_p;
    TLorentzVector lv_tgt_h(0, 0, 0, e_tgt_h);
    
    double e_tgt_c12 = m_c12;
    TLorentzVector lv_tgt_c12(0, 0, 0, e_tgt_c12);

    TLorentzVector lv_prim_H = lv_k + lv_tgt;
    TLorentzVector lv_prim_C = lv_k + lv_tgt_c12;
    TLorentzVector lv_prod_H = lv_prim_H - *lv_pip;
    TLorentzVector lv_prod_C = lv_prim_C - *lv_pip;

    mm_h = lv_prod_H.Mag();
    mm_c = lv_prod_C.Mag();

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
