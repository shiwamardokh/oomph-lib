#ifndef PLASTIC_STATE_HEADER
#define PLASTIC_STATE_HEADER
#include <vector>
#include "plasticity_tensor.h"

//-------------------------------------------------------------------------------------------------------------
// Name: plastic_state.h
//
// Purpose: The state bundle is the only place that knows which state index (N_STATE) holds what. It keeps the 
// state layout hidden from the rest of the solver; every other function goes through these helpers. 
// The finite element code should not access individual state indices directly. 
//
// Output: Sending packed and unpacked state bundles to plastic_constitutive_law.
//
// Clarification: Element class stores the bundle as N_STATE per Gauss point, it should interact with the state
// only through the six functions:
// N_STATE index      0             1             2             3             4             5           6
// finite strain  Cp_inv(1, 1)  Cp_inv(2, 2)  Cp_inv(3, 3)  Cp_inv(1, 2)  Cp_inv(2, 3)  Cp_inv(1, 3)  ebar_p
// small strain   eps_p(1, 1)   eps_p(2, 2)   eps_p(3, 3)   eps_P(1, 2)   eps_p(2, 3)   eps_(1, 3)    ebar_p
// so the trial state needs only the current F. Note: indices in the table are 1-based only for readability.
//-------------------------------------------------------------------------------------------------------------


namespace plast{
  const unsigned N_STATE = 7; //6 symmetric tensor components + 1 scalar

  //finite strain: state = { Cp_inv, ebar_p }
  void unpack_finite(const std::vector<double>& s, Mat3& Cp_inv, double& ebar_p);
  void pack_finite (const Mat3& Cp_inv, double ebar_p, std::vector<double>& s);
  void initial_state_finite(std::vector<double>& s);
  
  //small strain: state = { eps_p, ebar_p }
  void unpack_small(const std::vector<double>& s, Mat3& eps_p, double& ebar_p);
  void pack_small (const Mat3& eps_p, double ebar_p, std::vector<double>& s);
  void initial_state_small(std::vector<double>& s);
} 
#endif