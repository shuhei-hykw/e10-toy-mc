void
dispKpK0n_onBe()
{

  std::string file_name =  "output_k0n_onBe-13GeV.root";
  std::string file_path =  "../gen/KpK0n/rootfile/" + file_name;
  std::string pdf_path = "../pic/" + file_name + ".pdf";
  new TFile(file_path.c_str());
  gROOT->SetStyle("MyStyle");

  TTree *tree = (TTree*)gFile->Get("tree");

  TCut cut_theta("2 < theta_pi[0] && theta_pi[0] <14");
  TCut cut_mm("be_lambda*1000 < 40");

  TCanvas *c1 = new TCanvas("c1", "c1", 1280, 1280);
  c1->Divide(2,2);
  
  c1->cd(1);
  SetTitle(HB1(100, "h0", 60, -20, 40), "-B_{#Lambda} [MeV]", "");
  tree->Project("hist1_100", "be_lambda*1000", cut_theta && cut_mm);
  HG1(100)->Draw();

  c1->cd(2);
  SetTitle(HB2(200, "h1", 60, -20, 40, 150, 50, 200), "-B_{#Lambda} [MeV]", "pz_{#pi^{-}} [MeV/c]");
  tree->Project("hist2_200", "p_pi2[2]*1000:be_lambda*1000", cut_theta && cut_mm);
  HG2(200)->Draw();

  c1->cd(3);
  SetTitle(HB2(300, "h2", 100, -250, 250, 100, -250, 250), "px_{#pi^{-}} [MeV/c]", "py_{#pi^{-}} [MeV/c]");
  tree->Project("hist2_300", "p_pi2[1]*1000:p_pi2[0]*1000", cut_theta && cut_mm);
  HG2(300)->Draw();

  c1->cd(4);
  SetTitle(HB2(400, "h3", 100, -250, 250, 100, -250, 250), "px_{#pi^{+}}-px_{#pi^{-}} [MeV/c]", "py_{#pi^{+}} - py_{#pi^{-}} [MeV/c]");
  tree->Project("hist2_400", "(p_pi1[1]-p_pi2[1])*1000:(p_pi1[0]-p_pi2[0])*1000", cut_theta && cut_mm);
  HG2(400)->Draw();

  c1->cd(0);
  c1->Update();
  c1->Print(pdf_path.c_str());
}
