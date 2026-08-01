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

void gen_sigmam1385_onH()
{
  gROOT->SetStyle("MyStyle");

  TFile *f = new TFile("rootfile/output_S-1385pi+_onH.root","RECREATE");
  HB1(0, "cost_cm", 100,-1,1);

  double cost_cm;
  double theta_Spi[2], theta_LambdaPi[2];
  double p_Spi_abs[2], p_LambdaPi_abs[2];
  double p_Spi[2][3];
  double p_LambdaPi[2][3];
  double mm_h, mm_c, be_sigmam, be_lambda;
  double& pSks      = p_Spi_abs[1];
  double& theta_kpi = theta_Spi[1];
  TTree *tree = new TTree("tree", "tree");
  tree->Branch("cost_cm",  &cost_cm,     "cost_cm/D");
  tree->Branch("theta_Spi", theta_Spi,   "theta_Spi[2]/D");
  tree->Branch("p_Spi_abs", p_Spi_abs,   "p_Spi_abs[2]/D");
  tree->Branch("p_Spi1",    p_Spi[0],    "p_Spi1[3]/D");
  tree->Branch("p_Spi2",    p_Spi[1],    "p_Spi2[3]/D");

  tree->Branch("theta_LambdaPi", theta_LambdaPi,   "theta_LambdaPi[2]/D");
  tree->Branch("p_LambdaPi_abs", p_LambdaPi_abs,   "p_LambdaPi_abs[2]/D");
  tree->Branch("p_LambdaPi1",    p_LambdaPi[0],    "p_LambdaPi1[3]/D");
  tree->Branch("p_LambdaPi2",    p_LambdaPi[1],    "p_LambdaPi2[3]/D");

  tree->Branch("mm_h",     &mm_h,     "mm_h/D");
  tree->Branch("mm_c",     &mm_c,     "mm_c/D");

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

  // K-p -> Sigma- pi+
  double m_kpi[] = {
    HadronMass::m_sigmam1385/1000.,
    HadronMass::m_pi/1000.
  };

  // Sigma-(1385) -> Lambda pi-
  double m_decay[] = {
    HadronMass::m_lambda/1000.,
    HadronMass::m_pi/1000.
  };

  // CM uniform
  max_cs = 1;

  TRandom3 rand;
  rand.SetSeed(0);
  //  for(int i = 0; i<10000000; ++i){
  for(int i = 0; i<100000; ++i){
    double e_tgt = m_p;
    TLorentzVector lv_tgt(0, 0, 0, e_tgt);

    TLorentzVector lv_init = lv_k + lv_tgt;
    TVector3 vect_beta = lv_init.BoostVector();
    
    // Breit-Wigner
    double m_ystar = 0;
    do{
      m_ystar = rand.BreitWigner(HadronMass::m_sigmam1385/1000., HadronMass::g_sigmam1385/1000.);
    }while(m_ystar < HadronMass::m_sigmam/1000. || m_ystar > 1.6);
    m_kpi[0] = m_ystar;

    // Kpi rection of K-p -> Sigma(1385)- pi+
    TGenPhaseSpace kpi;
    kpi.SetDecay(lv_init, 2, m_kpi);
    double maxw = kpi.GetWtMax();
    double pb = 0, weight = 0;
    do{
      pb = rand.Uniform(maxw);
      weight = kpi.Generate();
    }while(weight < pb);

    TLorentzVector *lv_sigmap  = kpi.GetDecay(0);
    TLorentzVector *lv_pip     = kpi.GetDecay(1);
    lv_pip->Boost(-vect_beta);
    lv_sigmap->Boost(-vect_beta);
    cost_cm = cos(lv_pip->Theta());
    //    if(!gendSdO(cost_cm, fdcs, &rand)) continue;

    HF1(0, cost_cm);

    lv_sigmap->Boost(vect_beta);
    lv_pip->Boost(vect_beta);

    theta_Spi[0] = lv_sigmap->Theta()*Rad2Deg;
    p_Spi_abs[0] = lv_sigmap->P();
    p_Spi[0][0]  = lv_sigmap->Px();
    p_Spi[0][1]  = lv_sigmap->Py();
    p_Spi[0][2]  = lv_sigmap->Pz();

    theta_Spi[1] = lv_pip->Theta()*Rad2Deg;
    p_Spi_abs[1] = lv_pip->P();
    p_Spi[1][0]  = lv_pip->Px();
    p_Spi[1][1]  = lv_pip->Py();
    p_Spi[1][2]  = lv_pip->Pz();

    // Phase space of Sigma-(1385) -> Lambda pi-
    TGenPhaseSpace decay;
    decay.SetDecay(*lv_sigmap, 2, m_decay);
    maxw = decay.GetWtMax();
    pb = 0, weight = 0;
    do{
      pb = rand.Uniform(maxw);
      weight = decay.Generate();
    }while(weight < pb);

    TLorentzVector *lv_LambdaPi[2];
    for(int p = 0; p<2; ++p){
      lv_LambdaPi[p] = decay.GetDecay(p);
      
      theta_LambdaPi[p] = lv_LambdaPi[p]->Theta()*Rad2Deg;
      p_LambdaPi_abs[p] = lv_LambdaPi[p]->P();
      p_LambdaPi[p][0]  = lv_LambdaPi[p]->Px();
      p_LambdaPi[p][1]  = lv_LambdaPi[p]->Py();
      p_LambdaPi[p][2]  = lv_LambdaPi[p]->Pz();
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
