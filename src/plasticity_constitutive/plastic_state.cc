#include "plastic_state.h"
#include <cmath>
#include <stdexcept>

//-------------------------------------------------------------------------------------------------------------
// Name: plastic_state.cc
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

  //finite strain - packing
  void pack_finite (const Mat3& Cp_inv, double ebar_p, std::vector<double>& s){
    s.resize(N_STATE); //s is state
    //diagonal components
    s[0] = Cp_inv(0, 0);
    s[1] = Cp_inv(1, 1);
    s[2] = Cp_inv(2, 2);
    //off-diagonal components
    s[3] = Cp_inv(0, 1);
    s[4] = Cp_inv(1, 2);
    s[5] = Cp_inv(0, 2);
    s[6] = ebar_p;
  }

  //finite strain - unpacking
  void unpack_finite(const std::vector<double>& s, Mat3& Cp_inv, double& ebar_p){
    if (s.size() != N_STATE){
      throw std::invalid_argument("Invalid plastic state vector size");
    }
    Cp_inv.resize(3, 3);

		Cp_inv(0, 0) = s[0];
		Cp_inv(1, 1) = s[1];
		Cp_inv(2, 2) = s[2];

		Cp_inv(0, 1) = s[3];
		Cp_inv(1, 0) = s[3];
		Cp_inv(1, 2) = s[4];
		Cp_inv(2, 1) = s[4];
		Cp_inv(0, 2) = s[5];
		Cp_inv(2, 0) = s[5];
		
		ebar_p = s[6];
	}

	//finite strain - initialisation
	//Cp_inv_initial = I, ebar_p_initial = 0, so {1,1,1,0,0,0,0}.
	void initial_state_finite(std::vector<double>& s){
		s.resize(N_STATE);
		s[0] = 1.0;
		s[1] = 1.0;
		s[2] = 1.0;
		s[3] = 0.0;
		s[4] = 0.0;
		s[5] = 0.0;
		s[6] = 0.0;
	}

	//small strain - packing
	void pack_small (const Mat3& eps_p, double ebar_p, std::vector<double>& s){
    pack_finite(eps_p, ebar_p, s);
  }		

	//small strain - unpacking
	void unpack_small(const std::vector<double>& s, Mat3& eps_p, double& ebar_p){ 
    unpack_finite(s, eps_p, ebar_p);
	}		

	//small strain - initialisation
	//eps_p_initial = ebar_p_initial = 0, so {0,0,0,0,0,0,0}
	void initial_state_small(std::vector<double>& s){
		s.assign(N_STATE, 0.0);
	}
}


