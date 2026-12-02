#include "return_map.h"
#include "generic/matrices.h"
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>
#include <algorithm>
#include <limits>

//---------------------------------------------------------------------------------------------------------------
// Name: return_map.cc
//
// Purpose: The return map has an elastic predictor, a specialised von Mises radial return, a general Newton 
// solver, backtracking, and a consistent tangent. It contains two algorithms: the radial return (fast, for von
// Mises with isotropic elasticity) and the general Newton (any smooth criterion, and the reference to check
// the radial return against).
//
// Output: Given the elastic trial strain (eps_tr) and accumulated plastic strain at the current state(ebar_p_n),
// it returns the updated strain (ebar_p), the stress (tau), the consistent tangent, and whether it converged. 
// Return results to plastic_constitutive_law.
//
// Clarification: It is used unchanged by both the small- and the finite-strain paths. However,
// The algorithm only applies for monotonic J2 elastoplasticity with isotropic hardening
// and does not support non-monotonic hardening or softening behaviour.
//
// Extension: Other solvers can be added or replaced here but requires severe changes accordingly.
//---------------------------------------------------------------------------------------------------------------


namespace plast{

  namespace{
    //scaled Euclidean norm of a vector
    //||R|| = sqrt( sum_{i=0}^{8} (R[i]/strain_scale)^2 + (R[9]/stress_scale)^2 )
    double scaled_residual_norm(const Vec10& R, double strain_scale, double stress_scale){
      double sum = 0.0;
      for (unsigned i = 0; i < 9; ++i){
        double v = R[i] / strain_scale; //tensor residual
        sum += v * v;
      }
      double v = R[9] / stress_scale; //yield residual
      return std::sqrt(sum + v * v);
    }
  }


  ReturnMap::ReturnMap(const ElasticLaw* elastic_pt, const YieldCriterion* yield_pt,
                       const HardeningLaw* hardening_pt, const ReturnMapOptions& opts)
    : m_elastic_pt(elastic_pt),
      m_yield_pt(yield_pt),
      m_hardening_pt(hardening_pt),
      m_opts(opts)
    {

    //make sure pointers are not null
    if (elastic_pt == nullptr){
      throw std::invalid_argument("Elastic law pointer is null.");
    }
    if (yield_pt == nullptr){
      throw std::invalid_argument("Yield criterion pointer is null.");
    }
    if (hardening_pt == nullptr){
      throw std::invalid_argument("Hardening law pointer is null.");
    }

    //validate the members of the ReturnMapOptions
    if (!std::isfinite(m_opts.tol) || m_opts.tol <= 0.0){
      throw std::invalid_argument("Invalid Newton tolerence: " + std::to_string(m_opts.tol));
    }
    if (!std::isfinite(m_opts.yield_tol) || m_opts.yield_tol < 0.0){
      throw std::invalid_argument("Invalid yield tolerence: " + std::to_string(m_opts.yield_tol));
    }
    if (m_opts.max_iter <= 0){
      throw std::invalid_argument("Maximum iteration must be positive: " + std::to_string(m_opts.max_iter));
    }
  }

  //The dispatcher
  ReturnMapResult ReturnMap::compute(const Mat3& eps_tr, double ebar_p_n) const{
    if (!std::isfinite(ebar_p_n) || ebar_p_n < 0.0 || !m_hardening_pt->is_valid(ebar_p_n)){
      throw std::invalid_argument("Initial accumulated plastic strain is invalid.");
    }
    if(!finite_matrix(eps_tr) || eps_tr.nrow() != 3 || eps_tr.ncol() != 3){
      throw std::invalid_argument("Trial strain must be 3x3 matrix.");
    }


    //check for non-symmetric trial strain tensor
    double symmetry_tol = 1.0e-12 * std::max(1.0, matrix_frobenius_norm(eps_tr));
    for (unsigned i = 0; i < 3; ++i){
      for (unsigned j = i + 1; j < 3; ++j){
        if (std::abs(eps_tr(i, j) - eps_tr(j, i)) > symmetry_tol){
          throw std::invalid_argument("Trial strain must be symmetric.");
        }
      }
    }

    //current yield stress and its validations
    double sigma_y_n = m_hardening_pt->sigma_y(ebar_p_n); 
    if (!std::isfinite(sigma_y_n) || sigma_y_n < 0.0){
      throw std::runtime_error("Invalid initial yield stress.");
    }

    //---------------------------------------------------------------------------------
    //Elastic trial (predictor): Freeze plastic flow ∆γ = 0 (dgamma = 0)
    //---------------------------------------------------------------------------------

    //trial Kirchhoff stress and its validation
    Mat3 tau_tr(3, 3, 0.0);
    tau_tr = m_elastic_pt->stress(eps_tr); 
    if (!finite_matrix(tau_tr)){
      throw std::runtime_error("Nonfinite trial stress.");
    }

    //trial yield function (trial flow direction)
    double phi_tr = m_yield_pt->yield_function(tau_tr, sigma_y_n); 
    if (!std::isfinite(phi_tr)){
      throw std::runtime_error("Nonfinite trial yield function.");
    }

    //admissibility of the Elastic trial:
    //if Φ_tr <= 0: elastic step, accept the trial state:
    ReturnMapResult result;
    if (phi_tr <= m_opts.yield_tol * sigma_y_n){ 
      Mat9 D_e(9, 9, 0.0);
      D_e = m_elastic_pt->modulus();
      result.eps_e = eps_tr;
      result.ebar_p = ebar_p_n;
      result.tau = tau_tr;
      result.D = D_e;
      result.dgamma = 0.0;
      result.plastic = false;
      result.converged = true;
      result.iterations = 0;
    }
    //otherwise: perform the return mapping; radial return is on:
    else if (m_yield_pt->is_von_mises() && m_elastic_pt->is_isotropic() && !m_opts.force_general){ 
      radial_return (eps_tr, ebar_p_n, result);
    }
    //if none, then general Newton is on:
    else{ 
      general_newton(eps_tr, ebar_p_n, result);
    }
    return result;

    //---------------------------------------------------------------------------------
    //End of Elastic trial (predictor)
    //---------------------------------------------------------------------------------
  }
  //
  //
  // --------------------------------- Radial Return: J2 scalar reduction --------------------------------------
  /*Now the trial state is outside the yield surface. Therefore, plastic correction is necessary.
  For von Mises plasticity with isotropic hardening, the system collapses to a single scalar equation in 
  dgamma:
  r(Δγ)  = q_tr - 3μ * Δγ - σ_y(ebar_p_n + Δγ) = 0,
  so, r'(Δγ) = -3μ - dsigma_y(ebar_p_n + Δγ)

  Hence, the deviatoric direction is fixed by the trial state, only the magnitude changes.
  The unknown is just the scalar (dgamma).
  
  For the implemented finite-strain Hencky/von Mises model, the same scalar reduction holds in elastic
  logarithmic strain space; the constitutive wrapper performs the multiplicative state update.*/
  // -----------------------------------------------------------------------------------------------------------
  void ReturnMap::radial_return (const Mat3& eps_tr, double ebar_p_n, ReturnMapResult& result) const{
    Mat3 tau_tr(3, 3, 0.0);
    Mat3 s_tr(3, 3, 0.0);
    tau_tr = m_elastic_pt->stress(eps_tr); //trial stress
    double q_tr = m_yield_pt->equivalent_stress(tau_tr); //equivalent stress using trial stress
    s_tr = dev(tau_tr); //deviatoric trial stress
    double s_norm_tr = matrix_frobenius_norm(s_tr);
    
    if (!std::isfinite(q_tr) || q_tr <= 0.0 ||
        !std::isfinite(s_norm_tr) || s_norm_tr <= 0.0){
      throw std::runtime_error("Invalid radial-return trial state.");
    }

    //unit deviatoric flow direction:
    //N_hat = s_tr / ||s_tr||_F
    //
    //in radial return map, the plastic flow direction is evaluated at the trial stress and remains
    //fixed throughout the scalar iteration:
    //N = sqrt(3/2) * N_hat
    Mat3 unit_flow_dir(3, 3, 0.0);
    Mat3 flow_dir(3, 3, 0.0);
    for (unsigned i = 0; i < 3; ++i){
      for (unsigned j = 0; j < 3; ++j){
        unit_flow_dir(i, j) = s_tr(i,j)/s_norm_tr; 
        flow_dir(i, j) = std::sqrt(3.0/2.0) * unit_flow_dir(i, j); 
      }
    }
    
    //initials for the convergence loop
    double mu = m_elastic_pt->shear_modulus(); //shear modulus
    if (!std::isfinite(mu) || mu <= 0.0){
      throw std:: runtime_error("Invalid shear moduli.");
    }
    double phi_tr = q_tr - m_hardening_pt->sigma_y(ebar_p_n); //trial potential function
    if (!std::isfinite(phi_tr) || phi_tr <= 0.0){
      throw std::runtime_error("Radial return called for a non-plastic trial state.");
    }
    double dgamma = 0.0; //initial guess until |r|< (tol*sigma_y)
    double dgamma_lo = 0.0;
    double dgamma_hi = phi_tr/(3.0 * mu);
    unsigned iterations = 0;
    result.converged = false;

    //everytime dgamma changes, residual and residual derivative must be recalculated. 
    //define the scalar consistency residual:
    //r(Δγ) = q_tr - 3μΔγ - σ_y(ep_bar_n + Δγ)
    auto residual = [&](double dgamma){
      double q_np1 = q_tr - 3.0 * mu * dgamma; //corrected (current) equivalent stress
      return q_np1 - m_hardening_pt->sigma_y(ebar_p_n + dgamma); 
    };
    
    //define the derivative of the consistency residual:
    //r'(Δγ) = -3μ - σ_y'(ep_bar_n + Δγ)
    auto residual_derivative = [&](double dgamma){
      double res = - 3.0 * mu - m_hardening_pt->dsigma_y(ebar_p_n + dgamma); 
      return res;
    };
    if (!std::isfinite(dgamma_hi) || dgamma_hi <= 0.0
                                  || !m_hardening_pt->is_valid(ebar_p_n + dgamma_hi)){
      throw std::runtime_error("Invalid radial-return upper bracket.");
    }
    double r_hi = residual(dgamma_hi);
    if (!std::isfinite(r_hi) || r_hi > 0.0){
      throw std::runtime_error("Radial-return bracket does not contain a root.");
    }


    //convergence loop ------------------------------------------------------------------------
    // Newton-Raphson iteration with bisection safeguarding.
    //
    // Newton-Raphson update:
    // Δγ_(k+1) = Δγ_k - r(Δγ_k) / r'(Δγ_k)
    //
    // Update the bracket according to the sign of the residual:
    // r(Δγ) > 0  -> Δγ is below the solution (update lower bound)
    // r(Δγ) < 0  -> Δγ is above the solution (update upper bound)
    //
    // Accept the Newton candidate only if it is finite, lies
    // inside the bracket and satisfies the hardening validity conditions.
    //
    // Otherwise, perform a bisection update:
    // Δγ_(k+1) = (Δγ_lo + Δγ_hi) / 2
    //
    double stress_scale = std::max(1.0, q_tr);
    while (iterations < m_opts.max_iter){
      
      //evaluate residual at current dgamma
      double r = residual(dgamma);
      if (!std::isfinite(r)){
        throw std::runtime_error("Nonfinite radial-return residual.");
      }
      if (std::abs(r) <= m_opts.tol * stress_scale){
        result.converged = true;
        break;
      }
      
      //update the bracket
      if (r > 0.0){
        dgamma_lo = dgamma;
      }
      else{
        dgamma_hi = dgamma;
      }

      //evaluate residual derivative at current dgamma
      const double dr = residual_derivative(dgamma);

      //the Newton dgamma candidate
      double dgamma_candidate = std::numeric_limits<double>::quiet_NaN();
      if (std::isfinite(dr) && dr != 0.0){
        dgamma_candidate = dgamma - r / dr;
      }

      //accept Newton step only if finite and inside bracket
      //update dgamma
      //if perfect plastic, then dgamma_candidate = dgamma_high
      if (std::isfinite(dgamma_candidate) &&
          dgamma_candidate >= dgamma_lo &&
          dgamma_candidate <= dgamma_hi &&
          m_hardening_pt->is_valid(ebar_p_n + dgamma_candidate)){

        dgamma = dgamma_candidate;
      }
      else{
        //otherwise use bisection fallback
        dgamma = 0.5 * (dgamma_lo + dgamma_hi);
      } 

      ++iterations;
    }
    //end of convergence loop -------------------------------------------------------------------

    //check convergence
    const double r_final = residual(dgamma);
    if (!std::isfinite(r_final) ||
         std::abs(r_final) > m_opts.tol * stress_scale){

      throw std::runtime_error("Radial return did not converge.");
    }
    result.converged = true;


    //updates atfter convergence loop ------------------------------------------------------------
    //
    //update elastic strain:
    //eps_e_n1 = eps_tr - Δγ * N
    Mat3 eps_e_n1(3, 3, 0.0);
    for (unsigned i = 0; i < 3; ++i){
      for (unsigned j = 0; j < 3; ++j){
        eps_e_n1(i, j) = eps_tr(i, j) - dgamma * flow_dir(i, j);
      }
    }  
    result.eps_e = eps_e_n1;

    //update accumulated equivalent plastic strain:
    //ebar_p_(n+1) = ebar_p_n + Δγ
    result.ebar_p = ebar_p_n + dgamma;

    //update Cauchy stress (small-strain setting):
    // tau_(n+1) = De : eps_e_n1
    //In the finite-strain Hencky path, this same linear law returns Kirchhoff stress.
    result.tau = m_elastic_pt->stress(eps_e_n1);
    
    //other updates
    result.plastic = true;
    result.dgamma = dgamma;
    result.iterations = iterations; 
    //
    //end of updates for convergence loop ----------------------------------------------------------


    //Consistent elastoplastic tangent for J2 von Mises plasticity.
    //
    // H = dσ_y / d(ep_bar) evaluated at the updated plastic strain.
    //
    // D_ep = D_e
    //        - 6μ²(Δγ/q_tr) * I_dev
    //        + 6μ²(Δγ/q_tr - 1/(3μ + H))
    //          * (N_hat ⊗ N_hat)
    //
    //
    double dsigma_y = m_hardening_pt->dsigma_y(ebar_p_n + dgamma); 
    double tangent_denominator = 3.0 * mu + dsigma_y;
    if (!std::isfinite(tangent_denominator) || tangent_denominator <= 0.0){
      throw std::runtime_error("Invalid radial-return tangent denominator.");
    }

    //first and second coefficients
    double first_coeff = 6.0 * mu * mu * dgamma / q_tr; 
    double second_coeff = 6.0 * mu * mu * (dgamma / q_tr - 1.0/ tangent_denominator);

    //construct the dyadic product:
    //outer = N_hat ⊗ N_hat
    Mat9 outer(9, 9, 0.0);
    Mat9 D_ep(9, 9, 0.0);
    for (unsigned i = 0; i < 3; ++i){
      for (unsigned j = 0; j < 3; ++j){
        for (unsigned k = 0; k < 3; ++k){
          for (unsigned l = 0; l < 3; ++l){
            outer(idx(i,j), idx(k,l)) = unit_flow_dir(i,j) * unit_flow_dir(k,l);
          }
        }
      }
    }

    //assemble the consistent elastoplastic tangent:
    //D_ep = D_e - first_coeff*I_dev + second_coeff*outer
    const Mat9& D_e = m_elastic_pt->modulus();
    Mat9 I_dev = identity_dev();
    for (unsigned i = 0; i < 9; ++i){
      for (unsigned j = 0; j < 9; ++j){
        D_ep(i, j) = D_e(i, j) - first_coeff * I_dev(i, j) + second_coeff * outer(i, j);
      }
    }
    result.D = D_ep;


  } //end of Radial-Return analysis
  //
  //
  // ---------------------------------------- General Newton -----------------------------------------------
  /*Unlike radial return, we cannot assume that the trial deviatoric direction stays fixed.
  We must solve for the updated elastic strain and plastic multiplier simultaneously.
  The first nine entries represent the elastic strain tensor, and the tenth represents the plastic 
  multiplier.

  The unknown elastic strain is logarithmic in the finite-strain path, so this Newton solve and its
  //tangent are used there before the wrapper maps the returned strain to the multiplicative state.*/
  // ------------------------------------------------------------------------------------------------------
  void ReturnMap::general_newton(const Mat3& eps_tr, double ebar_p_n, ReturnMapResult& result) const{
    //initialise the Newton unknowns
    //initials correspond to trial elastic state
    Mat3 eps_e = eps_tr;
    double dgamma = 0.0;
    //Use a counter for the bounded local Newton iteration.
    unsigned iterations = 0;

    //initialise the result
    result.converged = false;
    result.plastic = false;

    //elastic constitutive tangent:
    //D_e = ∂τ / ∂eps_e
    Mat9 D_e = m_elastic_pt->modulus();

    //strain and stress reference scales are used to normalise the convergence criteria.
    double strain_scale = std::max(1.0, matrix_frobenius_norm(eps_tr));
    double stress_scale = std::max(1.0, std::abs(m_hardening_pt->sigma_y(ebar_p_n)));

    //Newton convergence loop ----------------------------------------------------------------------------
    while (true){

      //evaluate the current stress:
      //τ = D_e : eps_e
      Mat3 tau = m_elastic_pt->stress(eps_e);
      //in General Newton, the current associative plastic flow direction is recalculated at every
      // iteration using the current stress:
      //N = ∂f(τ) / ∂τ
      Mat3 N = m_yield_pt->flow_direction(tau);
      //evaluate the current yield stress:
      //σ_y = σ_y(ep_bar_n + Δγ)
      double sigma_y = m_hardening_pt->sigma_y(ebar_p_n + dgamma);
      
      //validations check
      if (!finite_matrix(tau) || !finite_matrix(N) || !std::isfinite(sigma_y)){
        throw std::runtime_error("Nonfinite general-Newton state.");
      }

      
      //tensorial residual from the additive elastoplastic strain decomposition:
      //R_eps = eps_e - eps_tr + Δγ * N(τ)
      //
      //the converged state must satisfy:
      //R_eps = 0
      Mat3 R_eps(3, 3, 0.0);
      for (unsigned i = 0; i < 3; ++i){
        for (unsigned j = 0; j < 3; ++j){
          R_eps(i, j) = eps_e(i, j) - eps_tr(i, j) + dgamma * N(i, j);   
        }
      } 


      //Yield consistency residual:
      //R_phi = f(τ, σ_y(ep_bar_n + Δγ))
      //
      //plastic consistency requires:
      //R_phi = 0
      const double R_phi = m_yield_pt->yield_function(tau, sigma_y);
      if (!std::isfinite(R_phi) || !finite_matrix(R_eps)){
        throw std::runtime_error("Nonfinite general-Newton residual.");
      }


      //convergence requires both the tensorial residual and yield consistency
      //residual to satisfy tolerance:
      //||R_eps||_F <= tol * strain_scale
      // |R_phi|    <= tol * stress_scale
      if (matrix_frobenius_norm(R_eps) <= m_opts.tol * strain_scale &&
                std::abs(R_phi) <= m_opts.tol * stress_scale){

        result.converged = true;
        break;
      }
      if (iterations >= m_opts.max_iter){
        throw std::runtime_error("General Newton did not converge.");
      }

    
      //assemble the 10-component nonlinear residual vector:
      //put tensor residual and yield residual in a vector called residual vector R
      //R = [vec(R_eps), R_phi]^T
      //R contains:
      //R[0:8] = tensor strain-decomposition residual
      //R[9]   = yield consistency residual
      Vec10 Rv(10, 0.0); 
      const Vec9 r_eps = to_vec9(R_eps);
      for (unsigned i = 0; i < 9; ++i){
        Rv[i] = r_eps[i];
      }
      Rv[9] = R_phi; 


      //derivative of the plastic flow direction with respect to stress:
      //H = ∂N / ∂τ
      //H is a fourth-order tensor represented as a 9x9 matrix.
      //it describes how the flow direction changes with stress.
      Mat9 H = m_yield_pt->flow_direction_derivative(tau); 
      if (!finite_matrix(H)){
        throw std::runtime_error("Nonfinite flow-direction derivative.");
      } 


      //Assemble Jacobian: ------------------------------------------------------------------------
      //unlike radial return, the flow direction changes as the stress changes. 
      //Therefore, its derivative must be included in the Jacobian.
      //
      //Top-left Jacobian block:
      //J11 = I + Δγ * H * D_e
      //H = ∂N/∂τ
      //D_e = ∂τ/∂eps_e
      oomph::DenseDoubleMatrix J(10, 10, 0.0);
      for (unsigned i = 0; i < 9; ++i){
        for (unsigned j = 0; j < 9; ++j){
          double sum = 0.0;
          for (unsigned k = 0; k < 9; ++k){
            sum += H(i, k) * D_e(k, j);
          }
          J(i, j) = ((i == j) ? 1.0 : 0.0) + dgamma * sum; 
        }
      }
      //
      //Top-right Jacobian block:
      //J12 = N
      Vec9 n(9, 0.0);
      n = to_vec9(N);
      for (unsigned j = 0; j < 9; ++j){
        J(j, 9) = n[j];
      }
      //
      //Bottom-left Jacobian block:
      //J21 = N^T * D_e
      for (unsigned j = 0; j < 9; ++j){
        double sum = 0.0;
        for (unsigned i = 0; i < 9; ++i){
          sum += n[i] * D_e(i, j);
        }
        J(9, j) = sum; 
      }
      //
      //Bottom-right Jacobian block:
      //J22 = -dσ_y/d(ep_bar)
      //where ep_bar = ebar_p_n + Δγ
      J(9, 9) = -m_hardening_pt->dsigma_y(ebar_p_n + dgamma);
      if (!finite_matrix(J)){
        throw std::runtime_error("Nonfinite Newton Jacobian.");
      }
      //
      //end of Jacobian assembly: --------------------------------------------------------------------
      

      //solve the Newton linear system:
      //J * Δx = -Rv
      //Δx = [vec(Δeps_e), Δ(Δγ)]^T
      //Now the actual Newton solver is solving a linear equation
      //Solve using oomphlib linear solver in DoubleMatrixBase
      oomph::Vector<double> rhs(10);
      Vec10 dx(10, 0.0);
      for (unsigned i = 0; i < 10; ++i){
        rhs[i] = - Rv[i];
      }
      J.solve(rhs, dx);


      //Backtracking line search:
      /*A full Newton step is not always guaranteed to decrease the nonlinear residual;
        therefore, introducing a step-length parameter becomes necessary:
        Start with a full Newton step:
        alpha = 1
      
        If the candidate does not decrease the residual norm, reduce the step length by half:
        alpha = alpha / 2
      
        Repeat until an acceptable candidate is found or the maximum number of attempts is reached. */
      double current_norm = scaled_residual_norm(Rv, strain_scale, stress_scale);
      double alpha = 1.0;
      bool accepted = false;
      
      //up to 20 times (this amount can change)
      for (unsigned attempt = 0; attempt < 20; ++attempt){ 
        //candidate elastic strain:
        //eps_e_candidate = eps_e + alpha * Δeps_e
        Mat3 eps_e_candidate(3, 3, 0.0);
        for (unsigned i = 0; i < 3; ++i){
          for (unsigned j = 0; j < 3; ++j){
            eps_e_candidate(i, j) = eps_e(i, j) + alpha * dx[idx(i, j)];
          }
        }
        
        //candidate plastic multiplier:
        //Δγ_candidate = Δγ + alpha * Δ(Δγ)
        double dgamma_candidate = dgamma + alpha * dx[9];
        
        //candidate accumulated equivalent plastic strain:
        //ebar_p_candidate = ep_bar_n + Δγ_candidate
        double ebar_p_candidate = ebar_p_n + dgamma_candidate;
        
        //check physical and numerical admissibility
        bool admissible = 
          finite_matrix(eps_e_candidate) &&
          std::isfinite(dgamma_candidate) &&
          dgamma_candidate >= 0.0 &&
          std::isfinite(ebar_p_candidate);
        if (admissible){
          admissible = m_hardening_pt->is_valid(ebar_p_candidate);
        }
        
        //check the admissibility of the candidate values
        if (admissible){
          double sigma_y_candidate = m_hardening_pt->sigma_y(ebar_p_candidate);
          double dsigma_y_candidate = m_hardening_pt->dsigma_y(ebar_p_candidate);
          admissible = std::isfinite(sigma_y_candidate) && std::isfinite(dsigma_y_candidate);
          
          if (admissible){
            //evaluate candidate stress:
            //tau_candidate = D_e : eps_e_candidate           
            Mat3 tau_candidate = m_elastic_pt->stress(eps_e_candidate);
            if (finite_matrix(tau_candidate)){
              //evaluate candidate flow direction:
              //N_candidate = N(tau_candidate)
              Mat3 N_candidate(3, 3, 0.0);
              bool flow_direction_defined = true;
              try{
                N_candidate = m_yield_pt->flow_direction(tau_candidate);
              }
              catch (const std::domain_error&){
                //An undefined candidate direction rejects this trial step; backtracking can try a smaller one.
                flow_direction_defined = false;
              }
              if (flow_direction_defined && finite_matrix(N_candidate)){

                //candidate tensor residual:
                //R_eps_candidate = eps_e_candidate - eps_tr
                //                + Δγ_candidate * N_candidate
                Mat3 R_eps_candidate(3, 3, 0.0);
                for (unsigned i = 0; i < 3; ++i){
                  for (unsigned j = 0; j < 3; ++j){
                    R_eps_candidate(i, j) = eps_e_candidate(i, j) - eps_tr(i, j)
                                          + dgamma_candidate * N_candidate(i, j);
                  }
                }
                //candidate yield residual:
                //R_phi_candidate = f(tau_candidate, sigma_y(ebar_candidate))
                double R_phi_candidate = m_yield_pt->yield_function(tau_candidate, sigma_y_candidate);
                //
                if (finite_matrix(R_eps_candidate) &&
                        std::isfinite(R_phi_candidate)){

                  //asemble candidate residual vector Rv
                  Vec10 Rv_candidate(10, 0.0);
                  Vec9 v = to_vec9(R_eps_candidate);
                  for (unsigned i = 0; i < 9; ++i){
                    Rv_candidate[i] = v[i];
                  }
                  Rv_candidate[9] = R_phi_candidate;
                  

                  //calculate the scaled candidate residual norm.
                  // Accept the candidate only if it decreases the residual norm:
                  // ||R_candidate||_scaled < ||R_current||_scaled
                  // Otherwise, reject the candidate and reduce alpha.
                  double candidate_norm = scaled_residual_norm(Rv_candidate, strain_scale, stress_scale);
                  if (std::isfinite(candidate_norm) && candidate_norm < current_norm){
                    eps_e = eps_e_candidate;
                    dgamma = dgamma_candidate;
                    accepted = true;
                    break;
                  }
                }
              }
            }
          }
        }
        alpha *= 0.5;
      }

      //if no acceptable Newton candidate is found, 
      //terminate the local constitutive update.
      if (!accepted){
        throw std::runtime_error("General Newton backtracking failed.");
      }
      //advance the Newton iteration counter.
      ++iterations;
    } //end of Newton convergence loop ----------------------------------------------------------------------

    //Final admissibility check:
    //A numerically converged solution must also satisfy
    //the physical constraints of the constitutive model.
    double ebar_final = ebar_p_n + dgamma;
    if (!std::isfinite(dgamma) || dgamma < 0.0
                               || !m_hardening_pt->is_valid(ebar_final)){
      throw std::runtime_error("Invalid converged plastic strain.");
    }

    //General consistent elastoplastic tangent D_ep ---------------------------------------------------
    //
    //step1: recalculate all constitutive quantities at the converged state
    //tau_final = D_e : eps_e
    //H = ∂N/∂tau
    //N = ∂f/∂tau
    //dsigma_y = dσ_y/d(ep_bar)
    Mat3 tau_final(3, 3, 0.0);
    tau_final = m_elastic_pt->stress(eps_e);
    Mat9 H(9, 9, 0.0);
    H = m_yield_pt->flow_direction_derivative(tau_final);
    Mat3 N(3, 3, 0.0);
    N = m_yield_pt->flow_direction(tau_final);
    Vec9 n = to_vec9(N);
    double dsigma_y = m_hardening_pt->dsigma_y(ebar_p_n + dgamma);

    //step2: construct the 9x9 tensor M
    //M = I + Δγ * H * D_e
    //where:
    //H = ∂N/∂tau
    //D_e = elastic constitutive tangent
    oomph::DenseDoubleMatrix M(9, 9, 0.0);
    for (unsigned i = 0; i < 9; ++i){
      for (unsigned j = 0; j < 9; ++j){
        double sum = 0.0;
        for (unsigned k = 0; k < 9; ++k){
          sum += H(i, k) * D_e(k, j);
        }
        M(i, j) = ((i == j) ? 1.0 : 0.0) + dgamma * sum;
      }
    }

    //step3: calculate M^(-1) column by column.
    //for each column j, solve:
    //M * x_j = e_j
    //where e_j is the j-th column of the identity matrix.
    //Store the resulting solution as column j of M_inv.
    Mat9 M_inv(9, 9, 0.0);
    for (unsigned j = 0; j < 9; ++j){
      Vec9 rhs(9, 0.0);
      Vec9 sol(9, 0.0);
      rhs[j] = 1.0; //create the identity column
      M.solve(rhs, sol);
      for (unsigned i = 0; i < 9; ++i){
        M_inv(i, j) = sol[i];
      }
    }

    //step3: estimate the numerical conditioning of M
    //check whether the computed inverse is likely to be numerically reliable
    //condition_number = ||M||_F * ||M^(-1)||_F
    //reject the tangent if M is numerically ill-conditioned.
    //
    //Note: the threshold of 1.0e12 might need to be modified.
    double norm_M = matrix_frobenius_norm(M);
    double norm_M_inv = matrix_frobenius_norm(M_inv);
    double condition_number = norm_M * norm_M_inv;
    if (!std::isfinite(condition_number) || condition_number > 1.0e12){
      throw std::runtime_error("M is singular or numerically ill-conditioned");
    }

    //step4: calculate the modified elastic tangent:
    //A = D_e * M^(-1)
    Mat9 A(9, 9, 0.0); 
    for (unsigned i = 0; i < 9; ++i){
      for (unsigned j = 0; j < 9; ++j){
        for (unsigned k = 0; k < 9; ++k){
          A(i, j) += D_e(i, k) * M_inv(k, j);
        }
      }
    }

    //step5: calculate:
    //An = A * N
    //nA = N^T * A
    Vec9 An(9, 0.0);
    Vec9 nA(9, 0.0);
    for (unsigned i = 0; i < 9; ++i){
      for (unsigned j = 0; j < 9; ++j){
        An[i] += A(i, j) * n[j];
        nA[i] += n[j] * A(j, i);
      }
    }

    //step5: denominator of the consistent elastoplastic tangent:
    //denominator = N^T * A * N + dsigma_y
    double denominator = dsigma_y;
    for (unsigned i = 0; i < 9; ++i){
      denominator += n[i] * An[i];
    }

    //step6: check for a singular or nearly singular denominator
    if (!std::isfinite(denominator) || std::abs(denominator) <= 1e-18){
      throw std::runtime_error("General consistent tangent: singular denominator");
    }

    //final step: assemble the general consistent elastoplastic tangent:
    //D_ep = A - (A*N ⊗ N^T*A) / denominator
    Mat9 D_ep(9, 9, 0.0);
    for (unsigned i = 0; i < 9; ++i){
      for (unsigned j = 0; j < 9; ++j){
        D_ep(i, j) = A(i, j) - An[i] * nA[j] / denominator;
      }
    }

    //end of General consistent elastoplastic tangent ---------------------------------------------------
    //final updates
    result.eps_e = eps_e;
    result.ebar_p = ebar_final;
    result.tau = tau_final;
    result.dgamma = dgamma;
    result.plastic = true;
    result.converged = true;
    result.iterations = iterations;
    result.D = D_ep;
  } //end of General newton
} //end of namespace plast