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

void gen_K0npi_onH()
{
  gROOT->SetStyle("MyStyle");

  TFile *f = new TFile("rootfile/output_K0npi_onH.root","RECREATE");
  HB1(0, "cost_cm", 100,-1,1);

  double cost_cm;
  double theta_K0npi[3], theta_pipi[2];
  double p_K0npi_abs[3], p_pipi_abs[2];
  double p_K0npi[3][3];
  double p_pipi[2][3];
  double mm_h, mm_c, be_sigmam, be_lambda;
  double& pSks      = p_K0npi_abs[2];
  double& theta_kpi = theta_K0npi[2];
  TTree *tree = new TTree("tree", "tree");
  tree->Branch("cost_cm",  &cost_cm,     "cost_cm/D");
  tree->Branch("theta_K0npi", theta_K0npi,   "theta_K0npi[3]/D");
  tree->Branch("p_K0npi_abs", p_K0npi_abs,   "p_K0npi_abs[3]/D");
  tree->Branch("p_K0npi1",    p_K0npi[0],    "p_K0npi1[3]/D");
  tree->Branch("p_K0npi2",    p_K0npi[1],    "p_K0npi2[3]/D");
  tree->Branch("p_K0npi3",    p_K0npi[2],    "p_K0npi3[3]/D");

  tree->Branch("theta_pipi", theta_pipi,   "theta_pipi[2]/D");
  tree->Branch("p_pipi_abs", p_pipi_abs,   "p_pipi_abs[2]/D");
  tree->Branch("p_pipi1",    p_pipi[0],    "p_pipi1[3]/D");
  tree->Branch("p_pipi2",    p_pipi[1],    "p_pipi2[3]/D");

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

  // Strangeness (for missing mass, don't change them)
  double m_lambda = HadronMass::m_lambda/1000.;
  double m_sigmam = HadronMass::m_sigmam/1000.;

  // K-p -> n K0 pi-
  double m_kpi[] = {
    HadronMass::m_neutron/1000.,
    HadronMass::m_K0/1000.,  // K0
    HadronMass::m_pi/1000.  // pi+
  };

  // K- -> pi- pi+
  double m_decay[] = {
    HadronMass::m_pi/1000.,
    HadronMass::m_pi/1000.
  };

  // CM uniform
  max_cs = 1;

  TRandom3 rand;
  rand.SetSeed(0);
  for(int i = 0; i<100000000; ++i){
    //  for(int i = 0; i<10000000; ++i){
    double e_tgt = m_p;
    TLorentzVector lv_tgt(0, 0, 0, e_tgt);

    TLorentzVector lv_init = lv_k + lv_tgt;
    TVector3 vect_beta = lv_init.BoostVector();
    
    // Kpi rection of K-p -> K0 n pi-
    TGenPhaseSpace kpi;
    kpi.SetDecay(lv_init, 3, m_kpi);
    double maxw = kpi.GetWtMax();
    double pb = 0, weight = 0;
    do{
      pb = rand.Uniform(maxw);
      weight = kpi.Generate();
    }while(weight < pb);

    TLorentzVector *lv_neutron  = kpi.GetDecay(0);
    TLorentzVector *lv_km       = kpi.GetDecay(1);
    TLorentzVector *lv_pim      = kpi.GetDecay(2);

    theta_K0npi[0] = lv_neutron->Theta()*Rad2Deg;
    p_K0npi_abs[0] = lv_neutron->P();
    p_K0npi[0][0]  = lv_neutron->Px();
    p_K0npi[0][1]  = lv_neutron->Py();
    p_K0npi[0][2]  = lv_neutron->Pz();

    theta_K0npi[1] = lv_km->Theta()*Rad2Deg;
    p_K0npi_abs[1] = lv_km->P();
    p_K0npi[1][0]  = lv_km->Px();
    p_K0npi[1][1]  = lv_km->Py();
    p_K0npi[1][2]  = lv_km->Pz();

    theta_K0npi[2] = lv_pim->Theta()*Rad2Deg;
    p_K0npi_abs[2] = lv_pim->P();
    p_K0npi[2][0]  = lv_pim->Px();
    p_K0npi[2][1]  = lv_pim->Py();
    p_K0npi[2][2]  = lv_pim->Pz();

    // Phase space of K- -> pi- pi+
    TGenPhaseSpace decay;
    decay.SetDecay(*lv_km, 2, m_decay);
    maxw = decay.GetWtMax();
    pb = 0, weight = 0;
    do{
      pb = rand.Uniform(maxw);
      weight = decay.Generate();
    }while(weight < pb);

    TLorentzVector *lv_pipi[2];
    for(int p = 0; p<2; ++p){
      lv_pipi[p] = decay.GetDecay(p);
      
      theta_pipi[p] = lv_pipi[p]->Theta()*Rad2Deg;
      p_pipi_abs[p] = lv_pipi[p]->P();
      p_pipi[p][0]  = lv_pipi[p]->Px();
      p_pipi[p][1]  = lv_pipi[p]->Py();
      p_pipi[p][2]  = lv_pipi[p]->Pz();
    }// for(p)

    // missig mass
    double e_tgt_h = m_p;
    TLorentzVector lv_tgt_h(0, 0, 0, e_tgt_h);
    
    double e_tgt_c12 = m_c12;
    TLorentzVector lv_tgt_c12(0, 0, 0, e_tgt_c12);

    TLorentzVector lv_prim_H = lv_k + lv_tgt;
    TLorentzVector lv_prim_C = lv_k + lv_tgt_c12;
    TLorentzVector lv_prod_H = lv_prim_H - *lv_pipi[1];
    TLorentzVector lv_prod_C = lv_prim_C - *lv_pipi[1];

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
