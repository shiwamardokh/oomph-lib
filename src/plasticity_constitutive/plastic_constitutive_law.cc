#include "plastic_constitutive_law.h"
#include "generic/matrices.h"
#include <cmath>
#include <stdexcept>

//---------------------------------------------------------------------------------------------------------------
// Name: plastic_constitutive_law.cc
//
// Purpose: This is the main class, the public face of the elastoplastic constitutive law. 
//
// Output: 
// 1) finite strain: a success/failure flag, Kirchhoff stress τ, updated material state `state_np1`, and spatial tangent a.
// 2) small strain: a success/failure flag, stress σ, updated state `state_np1`, and material tangent D.
// 3) optional finite-strain conversion: second Piola–Kirchhoff stress S and its material tangent `C_mat`.
//
// Clarification: Its finite-strain entry point takes the current deformation gradient F_n+1, and old state, then returns 
// Kirchhoff stress τ, updated state, and spatial tangent a, using finite-strain kinematics around the 
// return map. It also provides a small-strain entry point returning stress, updated state, and material 
// tangent D. It additionally provides a conversion from Kirchhoff stress and spatial tangent to second 
// Piola–Kirchhoff stress and material tangent for an element API that requires those quantities.
//---------------------------------------------------------------------------------------------------------------


namespace plast{

	//constructor
	PlasticConstitutiveLaw::PlasticConstitutiveLaw(const ElasticLaw* elastic_pt, const YieldCriterion* yield_pt, 
						const HardeningLaw* hardening_pt, const ReturnMapOptions& opts)
		: m_return_map(elastic_pt, yield_pt, hardening_pt, opts)
		{
	}

	//declaring a function that returns the number of state variables
	unsigned PlasticConstitutiveLaw::n_state () const{
		return N_STATE;
	}

	
	//finite-strain response: deformation gradient and old state in;
	//Kirchhoff stress, new state, and spatial tangent out.
	bool PlasticConstitutiveLaw::compute_response(const Mat3& F, const std::vector<double>& state_n, Mat3& tau, 
													std::vector<double>& state_np1, Mat9& a) const{
		if (!finite_matrix(F)){
    	return false;
  	}
		double J = determinant_3x3(F);
		if (!std::isfinite(J) || J <= 0.0){
    	return false;
  	}

		//read the old state: inverse plastic tensor and accumulated plastic strain.
		Mat3 Cp_inv_n(3, 3, 0.0); //old finite plastic strain
		double ebar_n; //old accumulated plastic strain
		unpack_finite(state_n, Cp_inv_n, ebar_n);

		//trial elastic left Cauchy–Green tensor: B_tr = F * Cp_inv_n * F^T
		Mat3 B_tr(3, 3, 0.0);
		for (unsigned i = 0; i < 3; ++i){
			for (unsigned j = 0; j < 3; ++j){
				for (unsigned a = 0; a < 3; ++a){
					for (unsigned b = 0; b < 3; ++b){
						B_tr(i, j) += F(i , a) * Cp_inv_n(a, b) * F(j, b);
					}
				}
			}
		}
		B_tr = sym(B_tr); //symmetrise the trial tensor
		
		//find eigenvalues of B_tr: its eigenvalues must be positive to take a logarithm.
		Vec3 b(3, 0.0); //principal values
    Mat3 V(3, 3, 0.0); //principal vectors
		spectral(B_tr, b, V);
		for (unsigned i = 0; i < 3; ++i){
		  if (!std::isfinite(b[i]) || b[i] <= 0.0){
				return false;
			}
		}

		//trial elastic logarithmic strain
		//eps_e_tr = 1/2 * log(B_tr), assembled from eigenvalues and eigenvectors.
    Vec3 log_strain_values(3, 0.0);
    for (unsigned i = 0; i < 3; ++i){
		  log_strain_values[i] = 0.5 * std::log(b[i]);
    }
		Mat3 eps_e_tr = assemble(log_strain_values, V); //trial logaritmic strain

		//run the return map to compute the updated elastic strain, stress, and tangent.
		ReturnMapResult res = m_return_map.compute(eps_e_tr, ebar_n); 
		if (!res.converged || !finite_matrix(res.eps_e) || !finite_matrix(res.tau)){
			return false;
		}
    
		//update elastic left Cauchy-Green tensor B_e = exp(2 * eps_e),
		//using the updated elastic strain's principal values and eigenvectors.
    Vec3 eps_e_values(3, 0.0); //i-th principal value of `res.eps_e`
    Mat3 eps_e_vectors(3, 3, 0.0); //the corresponding principal vector
    Mat3 eps_e_sym = sym(res.eps_e); //spectral requires symmetric matrix
    spectral(eps_e_sym, eps_e_values, eps_e_vectors);

		Vec3 b_e_values(3, 0.0);
    for (unsigned i = 0; i < 3; ++i){
      b_e_values[i] = std::exp(2.0 * eps_e_values[i]);
			if (!std::isfinite(b_e_values[i]) || b_e_values[i] <= 0.0){
      	return false;
    	}
    }
    Mat3 B_e_np1 = assemble(b_e_values, eps_e_vectors);

    //update the history: C_p_inv_np1 = F^-1 * B_e_np1 * F^-T.
    Mat3 Cp_inv_np1(3, 3, 0.0); //new finite plastic strain
    Mat3 Finv(3, 3, 0.0);
    Finv = inverse_3x3(F); 
    if (!finite_matrix(Finv)){
      return false;
    }
    for (unsigned i = 0; i < 3; ++i){
			for (unsigned j = 0; j < 3; ++j){
				for (unsigned a = 0; a < 3; ++a){
					for (unsigned b = 0; b < 3; ++b){
						Cp_inv_np1(i, j) += Finv(i , a) * B_e_np1(a, b) * Finv(j, b);
					}
				}
			}
		}
    Cp_inv_np1 = sym(Cp_inv_np1);
    if (!finite_matrix(Cp_inv_np1)){
      return false;
    }

		//compute the tangent using the trial tensor/eigensystem, then commit outputs.
  	Mat9 a_np1 = spatial_tangent(F, res.tau, res.D, B_tr, b, V);
    //Do not expose a response if the finite-strain tangent overflowed or became invalid.
    if (!finite_matrix(a_np1)){
      return false;
    }
    pack_finite(Cp_inv_np1, res.ebar_p, state_np1);

    //set outputs
    tau = res.tau;
		a = a_np1;
    return true;
	}


	//convert the return-map tangent to the spatial tangent used by the finite strain formulation.
  Mat9 PlasticConstitutiveLaw::spatial_tangent(const Mat3& F, Mat3& tau, const Mat9& D,
												 const Mat3& B_tr, const Vec3& b_tr, const Mat3& V) const{
        
    //Spatial Tangent: assembling a   
    /*spatial_tangent is the material’s instantaneous stiffness in the current configuration.
     It answers: If the deformation changes slightly, how much does the current Kirchhoff/Cauchy stress change?
     We have a tangent "D" with respect to logarithmic elastic strain.
		 However, our finite-strain calculation needs a tangent related to the deformation gradient F.
		 Therefore, spatial_tangent converts D into a.

		 The spatial tangent chain is:
      F -> B_tr -> eps_e_tr -> tau

  	 The return map gives the stress change caused by a change in trial
  	 elastic logarithmic strain:
      D = d(tau) / d(eps_e_tr)

     Since eps_e_tr = 1/2 * log(B_tr), a change in B_tr gives:
      d(eps_e_tr) = 1/2 * log_derivative : d(B_tr)

     Here log_derivative means d(log(B_tr)) / d(B_tr).

     For the spatial tangent, B4 maps a symmetric spatial deformation
     increment d to the corresponding change in B_tr:
      d(B_tr)_ij = d_ik * (B_tr)_kj + (B_tr)_ik * d_jk
      B4_ijkl = delta_ik * (B_tr)_jl + delta_jk * (B_tr)_il

     Therefore the material contribution is:
      d(tau) = 1/2 * D * log_derivative * B4 * d

     This is a spatial-tangent chain.

     Using stresst term of S4 = simga_il delta_jk:
      a = (1 / (2 * J)) * D * log_derivative * B4 - S4

  	 where:
      D               = return-map tangent
      log_derivative  = derivative of log(B_tr) with respect to B_tr
      B4              = spatial kinematic mapping defined above
      S4              = geometric stress correction
    */
		
		double J = determinant_3x3(F);
		if (!std::isfinite(J) || J <= 0.0){
    	throw std::invalid_argument("Spatial tangent requires det(F) > 0.");
  	}

		//log_derivative = d(log(B_tr))/d(B_tr).
		Mat3 theta = divided_differences_log(b_tr, 1.0e-10);
		Mat9 log_derivative = isotropic_derivative(theta, V);

		//B4_ijkl = delta_ik * B_tr_jl + delta_jk * B_tr_il.
		Mat9 B4(9, 9, 0.0); 
		for (unsigned i = 0; i < 3; ++i){
			for (unsigned j = 0; j < 3; ++j){
				for (unsigned k = 0; k < 3; ++k){
					for (unsigned l = 0; l < 3; ++l){
						double first = (i == k) ? B_tr(j, l) : 0.0;
						double second = (j == k) ? B_tr(i, l) : 0.0;
						B4(idx(i, j), idx(k, l)) = first + second;
					}
				}
			}
		}

		// chain_part = D * log_derivative * B4.
		Mat9 material_part(9, 9, 0.0); // D * log_derivative
		for (unsigned i = 0; i < 9; ++i){
			for (unsigned j = 0; j < 9; ++j){
				for (unsigned k = 0; k < 9; ++k){
					material_part (i, j) += D(i, k) * log_derivative(k, j);
				}
			}
		}
		Mat9 chain_part(9, 9, 0.0); //material_part * B4
		for (unsigned i = 0; i < 9; ++i){
			for (unsigned j = 0; j < 9; ++j){
				for (unsigned k = 0; k < 9; ++k){
					chain_part (i, j) += material_part(i, k) * B4(k, j);
				}
			}
		}
  
		//S4_ijkl = sigma_il * delta_jk, where sigma = tau / J.
		Mat9 S4(9, 9, 0.0); //stress term
		for (unsigned i = 0; i < 3; ++i){
			for (unsigned j = 0; j < 3; ++j){
				for (unsigned k = 0; k < 3; ++k){
					for (unsigned l = 0; l < 3; ++l){
						double delta_jk = (j == k) ? 1.0 : 0.0;
						S4(idx(i, j), idx(k, l)) = (tau(i, l) / J) * delta_jk;
					}
				}
			}
		}


		//spatial tangent a = D * log_derivative * B4 / (2J) - S4.
		Mat9 spatial(9, 9, 0.0); 
		for (unsigned i = 0; i < 9; ++i){
			for (unsigned j = 0; j < 9; ++j){
			spatial(i, j) = chain_part(i, j) / (2.0 * J) - S4(i, j);
			}
  	}
		return spatial;
	}


	//response for small strain
	bool PlasticConstitutiveLaw::compute_response_small(const Mat3& eps, const std::vector<double>& state_n, Mat3& sigma,
													std::vector<double>& state_np1, Mat9& D) const{
		
		//read the old state
		Mat3 eps_p_n(3, 3, 0.0); //old small plastic strain
		double ebar_n; //old accumulated plastic strain
		unpack_small(state_n, eps_p_n, ebar_n);

		//trial elastic strain: eps_e_tr = total strain - old plastic strain.
		Mat3 eps_e_tr(3, 3, 0.0);
		for (unsigned i = 0; i < 3; ++i){
			for (unsigned j = 0; j <3; ++j){
				eps_e_tr(i, j) = eps(i, j) - eps_p_n(i, j);
			}
		}

		//call return map solver for small strain
		ReturnMapResult res = m_return_map.compute(eps_e_tr, ebar_n); 
		if (!res.converged || !finite_matrix(res.eps_e) ||
        !finite_matrix(res.tau) || !finite_matrix(res.D)){
			return false;
    }

		//updated plastic strain eps_p_np1 = total strain - returned elastic strain
		Mat3 eps_p_np1(3, 3, 0.0); 
		for (unsigned i = 0; i < 3; ++i){
			for (unsigned j = 0; j <3; ++j){
				eps_p_np1(i, j) = eps(i, j) - res.eps_e(i, j);
			}
		}

		pack_small(eps_p_np1, res.ebar_p, state_np1);
		sigma = res.tau;
		D = res.D;

		return true;	
	}


	//Convert Kirchhoff stress and spatial tangent to second Piola-Kirchhoff
	//Conversion for oomph-lib’s solid API
	void PlasticConstitutiveLaw::to_second_piola_kirchhoff(const Mat3& F, Mat3& tau, 
												const Mat9& a, Mat3& S, Mat9& C_mat){
			
		if (!finite_matrix(F) || !finite_matrix(tau) || !finite_matrix(a)){
    	throw std::invalid_argument("PK2 conversion received nonfinite input.");
  	}
  	double J = determinant_3x3(F);
  	if (!std::isfinite(J) || J <= 0.0){
    	throw std::invalid_argument("PK2 conversion requires det(F) > 0.");
  	}

		Mat3 Finv(3, 3, 0.0); //inverse of F
		Finv = inverse_3x3(F);

		//second Piola–Kirchhoff stress: S = F^-1 * tau * F^-T.
		S = Mat3(3, 3, 0.0); 
		for (unsigned i = 0; i < 3; ++i){
			for (unsigned j = 0; j <3; ++j){
				for (unsigned k = 0; k < 3; ++k){
					for (unsigned l = 0; l < 3; ++l){
          	S(i, j) += Finv(i, k) * tau(k, l) * Finv(j, l);
        	}
      	}
    	}
  	} 

		//c_tau_ijkl = J*a_ijkl - delta_ik*tau_jl.
		Mat9 c_tau(9, 9, 0.0); 
		for (unsigned i = 0; i < 3; ++i){
			for (unsigned j = 0; j < 3; ++j){
				for (unsigned k = 0; k < 3; ++k){
					for (unsigned l = 0; l < 3; ++l){
						double delta_ik = (i == k) ? 1.0 : 0.0;
						c_tau(idx(i, j), idx(k, l)) = J * a(idx(i, j), idx(k, l)) - delta_ik * tau(j, l);
					}
				}
			}
		}


		//P_AB,ij = Finv_Ai * Finv_Bj.
		Mat9 P(9, 9, 0.0);  
		for (unsigned A = 0; A < 3; ++A){
			for (unsigned B = 0; B < 3; ++B){
				for (unsigned i = 0; i < 3; ++i){
					for (unsigned j = 0; j < 3; ++j){
						P(idx(A, B), idx(i, j)) = Finv(A, i) * Finv(B, j);
					}
				}
			}
		}


		//C_mat = P * c_tau * P^T
		C_mat = Mat9(9, 9, 0.0);
		Mat9 temp(9, 9, 0.0); //temp = P * c_tau2
		for (unsigned i = 0; i < 9; ++i){
	 		for (unsigned j = 0; j < 9; ++j){
    		for (unsigned k = 0; k < 9; ++k){
    			temp(i, j) += P(i, k) * c_tau(k, j);
    		}
  		}
		}

		// C_mat = temp * P^T
		//NOTE: This is the "fourth-order tangent, not the 3×3 deformation tensor C = F^T F.
		for (unsigned i = 0; i < 9; ++i){
  		for (unsigned j = 0; j < 9; ++j){
    		for (unsigned k = 0; k < 9; ++k){
      		C_mat(i, j) += temp(i, k) * P(j, k);
    		}
  		}
		}
		
	}
}

