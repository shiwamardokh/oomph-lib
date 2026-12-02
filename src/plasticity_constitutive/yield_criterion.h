#ifndef YIELD_CRITERION_HEADER
#define YIELD_CRITERION_HEADER
#include "plasticity_tensor.h"

//-----------------------------------------------------------------------------------------------------
// Name: yield_criterion.h
//
// Purpose: Describe the shape of the elastic domain q(tau) (the yield surface q=0), 
// its gradient N = ∂Phi/∂tau (the flow direction, for associated flow),
// and its second derivative (needed by the general Newton and its tangent). 
//
// Output: Sending Phi, ∂Phi/∂tau, and ∂^2Phi/∂tau^2 to return_map.
//
// Clarification: Only isotropic von Mises plasticity is implemented for now. 
// The material flow assumed to be associative flow, so the flow direction is the yield normal.
// 
// Extension: Other YieldCriterion subclasses can be added. For example,
// 1) Smooth surfaces (von Mises, Hill48, etc) have a unique normal everywhere, 
// so the return map solves for one plastic multiplier.
// 2) Faceted surfaces (Tresca, Mohr–Coulomb, etc) are piecewise-linear with corners where 
// the normal is non-unique, a fan of admissible directions meets.
// so the return map must admit a set of active surfaces and even more than one plastic multiplier.
//-----------------------------------------------------------------------------------------------------


namespace plast{
  class YieldCriterion{
  public:
    virtual ~YieldCriterion() {}
    virtual double equivalent_stress(const Mat3& tau) const = 0;
    virtual Mat3 flow_direction(const Mat3& tau) const = 0; //dPhi/dtau
    virtual Mat9 flow_direction_derivative(const Mat3& tau) const = 0; //d2Phi/dtau2
    virtual bool is_von_mises() const; //base: false
    double yield_function(const Mat3& tau, double sigma_y) const; //Phi = q - sigma_y
  };

  class VonMises : public YieldCriterion{
  public:
    double equivalent_stress(const Mat3& tau) const override;
    Mat3 flow_direction(const Mat3& tau) const override;
    Mat9 flow_direction_derivative(const Mat3& tau) const override;
    bool is_von_mises() const override;
  };
} 
#endif