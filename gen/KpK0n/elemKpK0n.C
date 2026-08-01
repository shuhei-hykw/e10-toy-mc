#include"TMath.h"
#include"TLegend.h"
#include"TLegendEntry.h"
#include"Math/IFunction.h"
#include"Math/SpecFuncMathMore.h"
#include"TSystem.h"

double userLegendre(double *x, double *par)
{
  //  static const double A[] = {0.169, 0.213, 0.282, 0.253, 0.185, 0.094, -0.013, -0.075, 0.031, -0.013}; // 1.8 GeV/c
  static const double A[] = {0.154, 0.169, 0.159, -0.044, 0.072, -0.044, 0.081, -0.143, 0.022, -0.012}; // 1.519 GeV/c
  //  static const double A[] = {0.168, 0.101, 0.113, -0.116, -0.003, -0.079, 0.110, -0.134, -0.043, 0.036}; // 1.478 GeV/c
  double ret=0;
  for(int i = 0; i<10; ++i){
    ret += A[i]*ROOT::Math::legendre(i, x[0]);
  }
  return ret;
}

void elemKpK0n()
{
  gROOT->SetStyle("MyStyle");
  gSystem->Load("libMathMore");

  // K- p -> K0 n @ 1.519 GeV/c
  // Nucl.Phys.B91 (1970) 12

  // IL Nuovo CIMENTO Vol 7 A, N. 3
  // K- p -> K0 n @ 1.514 GeV/c
  //  double cs_all   = 1.866; // mb
  //  double cs_all_e = 0.103; // mb

  // Legendre
  TF1 *f_lege = new TF1("userLege", userLegendre, -1, 1, 0);
  f_lege->SetLineColor(2);
  f_lege->SetLineWidth(1);
  f_lege->SetMinimum(0);
  f_lege->Draw();
    
}
