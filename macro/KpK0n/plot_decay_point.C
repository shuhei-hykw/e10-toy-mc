#include"TRandom.h"
#include"TRandom3.h"

// length unit : cm

const double kTgtThick = 1.89;
const double kOffset   = 1.00;
const double step      = 0.5;

double get_tgtz(TRandom3& rand)
{
  return (rand.Uniform()-0.5)*kTgtThick;
}

void
plot_decay_point()
{
  TRandom3 rand;
  rand.SetSeed(0);

  TH1F *zvtx = new TH1F("zvtx", "K0s decay point", 1000, -10, 100);
  zvtx->GetXaxis()->SetTitle("beam axis [cm]");
  zvtx->GetYaxis()->SetTitle("counts");

  const int kNumLoop = 100000;
  for(int i = 0; i<kNumLoop; ++i){
    zvtx->Fill(rand.Exp(7.71) + get_tgtz(rand));
  }

  zvtx->Draw();

  for(int i = 0; i<20; ++i){
    int bin_min = zvtx->GetXaxis()->FindBin(-3);
    int bin_max = zvtx->GetXaxis()->FindBin(kTgtThick/2. + step*i);

    double num_fake_vtx = zvtx->Integral(bin_min, bin_max);
    std::cout << "zpos: " << step*i << " ,Fake ratio: " << num_fake_vtx/kNumLoop << std::endl;
  }

}
