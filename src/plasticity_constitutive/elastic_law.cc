#include "elastic_law.h"
#include <cmath>
#include <string>
#include <stdexcept>

//----------------------------------------------------------------------------------------------
// Name: elastic_law.cc
//
// Purpose: The Hencky law of elasicity of the material evaluated at the current eps_e.
//
// Output: Sending stress (tau) and moduli (De) to return_map.
//
// Clarification: For metals the natural choice is the Hencky law, 
// a linear relation between Kirchhoff stress and logarithmic elastic strain, 
// which reduces to standard linear elasticity in the small-strain limit.
// 
// Extension: For anisotropic elasticity, ElasticLaw can be easily updated.
//----------------------------------------------------------------------------------------------


namespace plast{
  HenckyElasticity::HenckyElasticity(double E, double nu) 
    : m_mu(0.0), //shear modulus
      m_K(0.0), //bulk modulus
      m_De(9.0, 9.0, 0.0) //the modulus De = 2 * mu * Idev + K * (I ⊗ I)
      {
        if (!std::isfinite(E) || E <= 0.0){
          throw std::invalid_argument(
            "Young's modulus is invalid: " + std::to_string(E));
        }
        if (!std::isfinite(nu) || nu <= -1.0 || nu >= 0.5){
          throw std::invalid_argument(
            "Poisson's ratio is invalid: " + std::to_string(nu));
        }

        m_mu = E / (2.0 * (1 + nu)); 
        m_K = E / (3.0 * (1 - 2.0 * nu)); 

        //deviatori part of De
        Mat9 Idev = identity_dev();
        for (unsigned  r = 0; r < 9; ++r){
          for (unsigned  c = 0; c < 9; ++c){
            m_De(r, c) = 2.0 * m_mu * Idev(r, c);
          }
        }

        //volumetric part of De
        for (unsigned  a = 0; a < 3; ++a){
          for (unsigned  b = 0; b < 3; ++b){
            for (unsigned  c = 0; c < 3; ++c){
              for (unsigned  d = 0; d < 3; ++d){
                if (a == b && c == d){
                  m_De(idx(a, b), idx(c, d)) += m_K;
                }
              }
            }
          }
        }  
      }


  //calculate Kirchhoff stress for Hencky linear elasticity.
  // tau = De : epsilon_e = 2*mu*eps_e + lambda*tr(eps_e)*I
  Mat3 HenckyElasticity::stress(const Mat3& eps_e) const{        
    Mat3 tau(3, 3, 0.0); //Kirchhoff stress
    Mat3 d = dev(eps_e);

    double trace = eps_e(0, 0) + eps_e(1, 1) + eps_e(2, 2);
    for (unsigned  i = 0; i < 3; ++i){
      for (unsigned  j = 0; j < 3; ++j){
        tau(i, j) = 2.0* m_mu * d(i ,j);
        if (i == j){ tau(i, j) += m_K * trace; }
      }
    }
    return tau;
  }

  const Mat9& HenckyElasticity::modulus() const{
    return m_De;
  }
  bool HenckyElasticity::is_isotropic() const{ //if using an anisotropic elastic law, this must be false.
    return true;
  }
  double HenckyElasticity::shear_modulus() const{
    return m_mu;
  }
  double HenckyElasticity::bulk_modulus() const{
    return m_K;
  }   
}           
