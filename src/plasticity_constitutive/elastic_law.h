#ifndef ELASTIC_LAW_HEADER
#define ELASTIC_LAW_HEADER
#include "plasticity_tensor.h"

//----------------------------------------------------------------------------------------------
// Name: elastic_law.h
//
// Purpose: The Hencky law of elasicity of the material evaluated at the current eps_e.
//
// Output: Sending stress () and moduli () to return_map.
//
// Clarification: For metals the natural choice is the Hencky law, 
// a linear relation between Kirchhoff stress and logarithmic elastic strain, 
// which reduces to standard linear elasticity in the small-strain limit.
// 
// Extension: For anisotropic elasticity, ElasticLaw can be easily updated.
//----------------------------------------------------------------------------------------------


namespace plast{
  class ElasticLaw{
  public:
    virtual ~ElasticLaw() {}
    virtual Mat3 stress(const Mat3& eps_e) const = 0; //Kirchhoff stress from elastic logarithmic strain
    virtual const Mat9& modulus() const = 0;
    virtual bool is_isotropic() const = 0;
    virtual double shear_modulus() const = 0;
    virtual double bulk_modulus() const = 0;
  };
  
  class HenckyElasticity : public ElasticLaw{
  public:
    HenckyElasticity(double E, double nu);
    Mat3 stress(const Mat3& eps_e) const override;
    const Mat9& modulus() const override;
    bool is_isotropic() const override;
    double shear_modulus() const override;
    double bulk_modulus() const override;

  private:
    double m_mu;
    double m_K;
    Mat9 m_De;
  };
} 
#endif