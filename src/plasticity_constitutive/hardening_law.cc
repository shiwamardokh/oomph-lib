#include "hardening_law.h"
#include <cmath>
#include <stdexcept>
#include <string>

//-------------------------------------------------------------------------------------------------------------
// Name: hardening_law.cc
//
// Purpose: Isotropic hardening law: yield stress (sigma_y) as a function of the equivalent accuumulated
// plastic strain (ebar_p), and its slope with respect to ebar_p (dsigma_y).
//
// Output: Sending sigma_y and dsigma_y to return_map.
//
// Clarification: Isotropic hardening is governed by a single scalar internal variable,
// the accumulated equivalent plastic strain (ebar_p). Its evolution is governed by a plastic multiplier rate,
// which in here is ebar_p_dot = gamma_dot. However, the evolution of the plastic multiplier happens during the
// plastic constitutive update.
// Linear hardening, Voce hardening, and Swift hardening have been defined here. 
// 
// Extension: Other types of isotropic hardening can be easily added to HardeningLaw. 
// To add anisotropic hardening or other types of hardening models, changes must be made to the main class.
// This code is for associative flow where Ψ = Φ, so the flow direction is the yield normal N = ∂Φ/∂τ .
//-------------------------------------------------------------------------------------------------------------


namespace plast{
  namespace {
    void validate_ebar_p(double ebar_p) {
        if (!std::isfinite(ebar_p) || ebar_p < 0.0) {
            throw std::invalid_argument(
                "ebar_p must be finite and non-negative: "
                + std::to_string(ebar_p));
        }
    }

    double validate_result(double value) {
    if (!std::isfinite(value)) {
        throw std::overflow_error(
            "Hardening model produced a non-finite result.");
    }
    return value;
    }
  }

  //linear hardening model
  //sigma_y = sigma0 + H*ebar_p
  LinearHardening::LinearHardening(double sigma0, double H)
    : m_sigma0(sigma0),
      m_H(H)
    {
      if (!std::isfinite(sigma0) || sigma0 <= 0.0){
        throw std::invalid_argument(
          "sigma0 is invalid: " + std::to_string(sigma0));
      }
      if (!std::isfinite(H) || H < 0.0){
        throw std::invalid_argument(
          "H is invalid: " + std::to_string(H));
      }
    }

  //returns simga_y and dsigma_y and check for validations
  double LinearHardening::sigma_y(double ebar_p) const{
    validate_ebar_p(ebar_p);
    //Keep each hardening response local so the law remains stateless across Gauss points.
    double result = m_sigma0 + m_H * ebar_p;
    return validate_result(result);
  }
  double LinearHardening::dsigma_y(double ebar_p) const{
    validate_ebar_p(ebar_p);
    return m_H;
  }
  bool LinearHardening::is_valid(double ebar_p) const{
    return std::isfinite(ebar_p) && ebar_p >= 0.0;
  }
  
  //Voce hardening model
  //sigma_y = sigma0 + (sigma_inf - sigma0)(1 - exp(-delta*ebar_p)) + H*ebar_p
  VoceHardening::VoceHardening(double sigma0, double sigma_inf, double delta, double H)
    : m_sigma0(sigma0),
      m_sigma_inf(sigma_inf),
      m_delta(delta),
      m_H(H)
    {
      if (!std::isfinite(sigma0) || sigma0 <= 0.0){
        throw std::invalid_argument(
          "sigma0 is invalid: " + std::to_string(sigma0));
      }
      if (!std::isfinite(sigma_inf) || sigma_inf < sigma0){
        throw std::invalid_argument(
          "sigma_inf is invalid: " + std::to_string(sigma_inf));
      }
      if (!std::isfinite(delta) || delta <= 0.0){
        throw std::invalid_argument(
          "delta is invalid: " + std::to_string(delta));
      }
      if (!std::isfinite(H) || H < 0.0){
        throw std::invalid_argument(
          "H is invalid: " + std::to_string(H));
      }      
  }

  //returns simga_y, dsigma_y, and validations
  double VoceHardening::sigma_y(double ebar_p) const{
    validate_ebar_p(ebar_p);
    double decay = std::exp(-m_delta * ebar_p);
    double result = m_sigma0 + (m_sigma_inf - m_sigma0) * (1.0 - decay) + m_H * ebar_p;
    return validate_result(result);
  }
  double VoceHardening::dsigma_y(double ebar_p) const{
    validate_ebar_p(ebar_p);
    double decay = std::exp(-m_delta * ebar_p);
    double result = m_delta * (m_sigma_inf - m_sigma0) * decay + m_H;
    return validate_result(result);
  }  
  bool VoceHardening::is_valid(double ebar_p) const{
    return std::isfinite(ebar_p) && ebar_p >= 0.0;
  }

  //Swift hardening model
  //sigma_y = K*(eps0 + ebar_p)^n
  SwiftHardening::SwiftHardening(double K, double eps0, double n)
    : m_K(K),
      m_eps0(eps0),
      m_n(n)
    {
      if (!std::isfinite(K) || K <= 0.0){
        throw std::invalid_argument(
          "K is invalid: " + std::to_string(K));
      }
      if (!std::isfinite(eps0) || eps0 <= 0.0){
        throw std::invalid_argument(
          "eps0 is invalid: " + std::to_string(eps0));
      }
      if (!std::isfinite(n) || n <= 0.0 || n > 1.0){
        throw std::invalid_argument(
          "n is invalid: " + std::to_string(n));
      } 
  }

  //returns sigma_y, dsigma_y, and validations
  double SwiftHardening::sigma_y(double ebar_p) const{
    validate_ebar_p(ebar_p);
    double result = m_K * std::pow(m_eps0 + ebar_p, m_n);
    return validate_result(result);
  }
  double SwiftHardening::dsigma_y(double ebar_p) const{
    validate_ebar_p(ebar_p);
    double result = m_n * m_K * std::pow(m_eps0 + ebar_p, m_n - 1.0);
    return validate_result(result);
  } 
  bool SwiftHardening::is_valid(double ebar_p) const{
    return std::isfinite(ebar_p) &&
           ebar_p >= 0.0 &&
           std::isfinite(m_eps0 + ebar_p) &&
           (m_eps0 + ebar_p) > 0.0;
  }
}