#ifndef PLASTIC_CONSTITUTIVE_LAW_HEADER
#define PLASTIC_CONSTITUTIVE_LAW_HEADER

#include <vector>
#include "plastic_state.h"
#include "return_map.h"

//---------------------------------------------------------------------------------------------------------------
// Name: plastic_constitutive_law.h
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
	class PlasticConstitutiveLaw{
	public:
		PlasticConstitutiveLaw(const ElasticLaw* elastic_pt, const YieldCriterion* yield_pt, 
						const HardeningLaw* hardening_pt, const ReturnMapOptions& opts = ReturnMapOptions());
				
		unsigned n_state () const;

		//finite strain: using F => Kirchhoff stress and spatial tangent a
		bool compute_response(const Mat3& F, const std::vector<double>& state_n, Mat3& tau, 
									        std::vector<double>& state_np1, Mat9& a) const;
			
		//small strain: using eps => stress and material tangent D
		bool compute_response_small(const Mat3& eps, const std::vector<double>& state_n, 
			                Mat3& sigma, std::vector<double>& state_np1, Mat9& D) const;
			
		//conversion's for oomph-lib's PK2-based solid API (according to the implementation manual)
		static void to_second_piola_kirchhoff(const Mat3& F, Mat3& tau, 
												const Mat9& a, Mat3& S, Mat9& C_mat);

	private:
		Mat9 spatial_tangent(const Mat3& F, Mat3& tau, const Mat9& D,
								const Mat3& B_tr, const Vec3& b_tr, const Mat3& V) const;
		ReturnMap m_return_map;
		
	};
}
#endif
