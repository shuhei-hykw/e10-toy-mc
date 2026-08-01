#include"TRandom.h"
#include"TRandom3.h"

const int kNSig       = 68; // 14 days
const double kMeanGs  = -7;
const double kMeanEx  = -2.4;
const double kSigma   = 1.0615711;

void
drawExclusive()
{
  gROOT->SetStyle("MyStyle");
  
  new TFile("../gen/KpK0n/rootfile/output_k0n_onBe-15GeV-gb200.root");
  TTree *tree = (TTree*)gFile->Get("tree");

  TH1F *hist[10];
  hist[0] = new TH1F("inclusive", "inclusive", 40, -20, 20);
  hist[1] = new TH1F("signal",    "signal", 40, -20, 20);
  hist[2] = new TH1F("all",       "all", 40, -20, 20);

  tree->Project("inclusive", "1000*be_lambda", "2 < theta_kpi && theta_kpi < 14");

  // Signal //
  TRandom3 rand;
  rand.SetSeed(0);

  for(int i = 0; i<kNSig; ++i){
    hist[1]->Fill(rand.Gaus(kMeanGs, kSigma));
  }

  for(int i = 0; i<kNSig; ++i){
    hist[1]->Fill(rand.Gaus(kMeanEx, kSigma));
  }

  // Draw //
  TCanvas *c1 = new TCanvas("c1", "c1", 1200, 400);
  c1->Divide(2,1);
  c1->cd(1);
  
  hist[2]->SetTitle("Missing mass");
  hist[2]->GetXaxis()->SetTitle("-B_{#Lambda} [MeV]");
  hist[2]->GetYaxis()->SetTitle("Counts");
  
  hist[2]->Add(hist[0]);
  hist[2]->Add(hist[1]);
  hist[2]->Draw();
  
  hist[0]->SetLineStyle(2);
  hist[0]->Draw("same");
  hist[1]->SetLineColor(2);
  hist[1]->Draw("same");
  
  c1->cd(2);
  hist[2]->Draw();
}
