#ifndef HARDENING_LAW_HEADER
#define HARDENING_LAW_HEADER
#include "plasticity_tensor.h"

//-------------------------------------------------------------------------------------------------------------
// Name: hardening_law.h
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

  //isotropic hardening
  class HardeningLaw{
  public:
    virtual ~HardeningLaw() {}
    virtual double sigma_y(double ebar_p) const = 0; //yield stress
    virtual double dsigma_y(double ebar_p) const = 0;  //d sigma_y / d ebar_p

    //check whether ebar_p belongs to the hardening law's domain
    virtual bool is_valid(double ebar_p) const = 0;
  };


  //linear hardening
  class LinearHardening : public HardeningLaw{
  public:
    LinearHardening(double sigma0, double H);
    double sigma_y(double ebar_p) const override;
    double dsigma_y(double ebar_p) const override;
    bool is_valid(double ebar_p) const override;

  private:
    double m_sigma0;
    double m_H;
  };

  //Voce hardening
  class VoceHardening : public HardeningLaw{
  public:
    VoceHardening(double sigma0, double sigma_inf, double delta, double H);
    double sigma_y(double ebar_p) const override;
    double dsigma_y(double ebar_p) const override;
    bool is_valid(double ebar_p) const override;

  private:
    double m_sigma0;
    double m_sigma_inf;
    double m_delta;
    double m_H;
  };

  //Swift hardening
  class SwiftHardening : public HardeningLaw{
  public:
    SwiftHardening(double K, double eps0, double n);
    double sigma_y(double ebar_p) const override;
    double dsigma_y(double ebar_p) const override;
    bool is_valid(double ebar_p) const override;

  private:
    double m_K;
    double m_eps0;
    double m_n;
  };
} 
#endif