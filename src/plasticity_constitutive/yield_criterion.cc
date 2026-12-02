#include "yield_criterion.h"
#include "generic/matrices.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <cassert>

//-----------------------------------------------------------------------------------------------------
// Name: yield_criterion.cc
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
  
  //just an initial checking, can be applied to any yield criterion
  bool YieldCriterion::is_von_mises() const{ 
    return false;
  }

  //Phi = q(tau) - sigma_y
  //tau: Kirchhoff stress
  //simga_y: yield stress
  double YieldCriterion::yield_function(const Mat3& tau, double sigma_y) const{
    return equivalent_stress(tau) - sigma_y; 
  }
  
  //von Mises equivalent stress: q = sqrt((3.0 / 2.0) * dev(tau) : dev(tau))
  double VonMises::equivalent_stress(const Mat3& tau) const{
    Mat3 dev_s = dev(tau); //deviatoric part of the Kirchhoff stress
    double s_norm = matrix_frobenius_norm(dev_s);
    double q = std::sqrt(3.0 / 2.0) * s_norm;
    return q;
  }

  //flow direction (normalised) for associative flow. This function must change if non-associative flow.
  //N = d(Phi)/d(tau) = sqrt(3.0 / 2.0) * dev(tau) / ||dev(tau)||
  Mat3 VonMises::flow_direction(const Mat3& tau) const{
    Mat3 flow_dir(3, 3, 0.0);
    Mat3 dev_s = dev(tau);
    double s_norm = matrix_frobenius_norm(dev_s);
    double tol = 1e-14 * (1.0 + matrix_frobenius_norm(tau));
    if (s_norm < tol){
      throw std::domain_error("von Mises flow direction is undefined");
    }
    
    const double factor = std::sqrt(3.0/2.0) / s_norm;
    for (unsigned i = 0; i < 3; ++i){
      for (unsigned j = 0; j < 3; ++j){
        flow_dir(i, j) = factor * dev_s(i,j);
      }
    }

    return flow_dir;
  }

  //flow direction derivative
  //d2Phi/dtau2 = dN/d(tau) = sqrt(3/2) / ||s||_F * (Idev - (s ⊗ s) / ||s||_F^2),
  //where s = dev(tau).
  //Returns a fourth-order tensor represented as a 9x9 matrix.
  Mat9 VonMises::flow_direction_derivative(const Mat3& tau) const{
    Mat9 flow_dir_d(9, 9, 0.0);
    Mat3 dev_s = dev(tau);
    double s_norm = matrix_frobenius_norm(dev_s);
    double tol = 1e-14 * (1.0 + matrix_frobenius_norm(tau));
    if (s_norm < tol){
      throw std::domain_error("von Mises flow direction is undefined");
    }
    
    const double factor = std::sqrt(3.0/2.0) / s_norm;
    Mat9 Idev = identity_dev();

    for (unsigned a = 0; a < 3; ++a){
      for (unsigned b = 0; b < 3; ++b){
        for (unsigned c = 0; c < 3; ++c){
          for (unsigned d = 0; d < 3; ++d){
            flow_dir_d(idx(a,b), idx(c,d)) =
                                            factor * (Idev(idx(a,b), idx(c,d))
                                            - dev_s(a,b) * dev_s(c,d) / (s_norm * s_norm));
          }
        }
      }
    }

    //check that the flow direction is unchanged by adding hydrostatic stress: ||dN/dtau:tau|| < 1e-10
    Mat3 result(3, 3, 0.0);
    for (unsigned a = 0; a < 3; ++a){
      for (unsigned b = 0; b < 3; ++b){
        for (unsigned c = 0; c < 3; ++c){
          for (unsigned d = 0; d < 3; ++d){
            result(a, b) += flow_dir_d(idx(a, b), idx(c, d)) * tau(c, d);
          }
        }
      }
    }
    //The flow direction is homogeneous in deviatoric stress, so this contraction should vanish.
    const double error = matrix_frobenius_norm(result);
    //Scale the assertion by the operands so high hydrostatic stress does not cause a false failure.
    const double contraction_scale = std::max(
      1.0, matrix_frobenius_norm(flow_dir_d) * matrix_frobenius_norm(tau));
    assert(error <= 1.0e-10 * contraction_scale);

    return flow_dir_d;
  }

  bool VonMises::is_von_mises() const{ //when having multiple yield criterions, this needs to be checked.
    return true;
  }
}
