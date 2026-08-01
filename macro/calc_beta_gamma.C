const int kMass = 0;
const int kCtau = 1;

void
calc_beta_gamma()
{
  double pathL = 8.0; // m
  //  double mom   = 1375; // MeV/c
  double mom   = 1430; // MeV/c

  double param[] = {497.614, 2.6842}; // K+-
    //double param[] = {493.677, 3.711}; // K+-
  //  double param[] = {139.570, 7.8045}; // K+-

  double energy = sqrt(param[kMass]*param[kMass] + mom*mom);
  TLorentzVector lv(0, 0, mom, energy);

  double beta  = lv.Beta();
  double gamma = lv.Gamma();
  double beta_gamma = beta*gamma;

  double bg_ctau = beta_gamma*param[kCtau];
  double decay_factor = exp(-pathL/bg_ctau);

  std::cout << "Mass: " << param[kMass] << " MeV/c2, ctau: " << param[kCtau] << " m" << std::endl;
  std::cout << "beta: " << beta << ", gamma: " << gamma << ", beta*gamma: " << beta_gamma << std::endl;
  std::cout << "bg_ctau: " << bg_ctau << ", decay_factor: " << decay_factor << std::endl;
  
}
