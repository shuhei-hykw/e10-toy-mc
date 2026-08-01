#include"TRandom.h"
#include"TRandom3.h"

const int kNSig    = 68; // 14 days
const double kMean  = -9;
const double kSigma = 1.0615711;

void
drawInclusive()
{
  gROOT->SetStyle("MyStyle");
  
  new TFile("../gen/KpK0n/rootfile/output_k0n_onBe-15GeV-gb5000.root");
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
    hist[1]->Fill(rand.Gaus(kMean, kSigma));
  }


  // Draw //
  hist[0]->SetLineStyle(3);
  hist[0]->SetTitle("Missing mass");
  hist[0]->GetXaxis()->SetTitle("-B_{#Lambda} [MeV]");
  hist[0]->GetYaxis()->SetTitle("Counts");
  hist[0]->Draw();
  hist[1]->SetLineColor(2);
  hist[1]->Draw("same");
  
  hist[2]->Add(hist[0]);
  hist[2]->Add(hist[1]);
  hist[2]->Draw("same");
}
