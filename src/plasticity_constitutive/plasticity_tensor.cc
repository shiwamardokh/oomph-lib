#include "plasticity_tensor.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

//----------------------------------------------------------------------------------------------
// Name: plasticity_tensor.cc
//
// Purpose: All tensor arithmetic and nothing else.
//----------------------------------------------------------------------------------------------

namespace plast{

  //check dimension validation of the tensors and vectors
  void check_mat3(const Mat3& A){
    if (A.nrow() != 3 || A.ncol() != 3){
      throw std::invalid_argument("Expected a 3x3 matrix");
    }
  }
  void check_mat9(const Mat9& T){
    if (T.nrow() != 9 || T.ncol() != 9){
      throw std::invalid_argument("Expected a 9x9 matrix");
    }
  }
  void check_vec3(const Vec3& v){
    if (v.size() != 3){
      throw std::invalid_argument("Expected a vector of length 3");
    }
  }
  void check_vec9(const Vec9& v){
    if (v.size() != 9){
      throw std::invalid_argument("Expected a vector of length 9");
    }
  }
  void check_vec10(const Vec10& v){
    if (v.size() != 10){
      throw std::invalid_argument("Expected a vector of length 10");
    }
  }

  
//a second-order tensor can be represented as a vector, 
// and how a fourth-order tensor acts on a second-order tensor.
  Vec9 to_vec9(const Mat3& A){
    check_mat3(A);
    Vec9 v(9, 0.0);
    for (unsigned a = 0; a < 3; a++){
      for (unsigned b = 0; b < 3; b++){
        v[idx(a, b)] = A(a, b);
      }
    }
    return v;
  }

  Mat3 from_vec9(const Vec9& v){
    check_vec9(v);
    Mat3 A(3, 3, 0.0);
    for (unsigned a = 0; a < 3; a++){
      for (unsigned b = 0; b < 3; b++){
        A(a, b) = v[idx(a, b)];
      }
    }
    return A;
  }


  //if a matrix is not finite, return false
  bool finite_matrix(const oomph::DenseMatrix<double>& A){
    for (unsigned i = 0; i < A.nrow(); ++i){
      for (unsigned j = 0; j < A.ncol(); ++j){
        if (!std::isfinite(A(i, j))){
          return false;
        }
      }
    }
    return true;
  }


  //flatenning A to a vector: result_vector = T[9x9] * A_vector
  //then flatenning the result_vector to a second-order tensor gives B[3x3]
  Mat3 apply(const Mat9& T, const Mat3& A){
    check_mat9(T);
    check_mat3(A);
    const Vec9 A_vector = to_vec9(A);
    Vec9 result_vector(9, 0.0);
    for (unsigned i = 0; i < 9; i++){
      for (unsigned j = 0; j < 9; j++){
        result_vector[i] += T(i, j) * A_vector[j];
      }
    }
    return from_vec9(result_vector); //B[3x3]
  }


  //symmetric part of a tensor A: 0.5 * (A + A^T)
  Mat3 sym(const Mat3& A){
    check_mat3(A);
    Mat3 result(3, 3, 0.0);
    for (unsigned a = 0; a < 3; a++){
      for (unsigned b = 0; b < 3; b++){
        result(a, b) =  0.5 * (A(a, b) + A(b, a));
      }
    }
    return result;
  }


  //deviatoric part of the tensor A: A - (1/3)*trace(A)
  Mat3 dev(const Mat3& A){
    check_mat3(A);
    Mat3 result = A;
    double trace = A(0, 0) + A(1, 1) + A(2, 2);
    for (unsigned a = 0; a < 3; a++){
      result(a, a) -= trace / 3.0;
    }
    return result; 
  }


  //contract two second-order tensors: A:B
  double contract(const Mat3& A, const Mat3& B){
    check_mat3(A);
    check_mat3(B);
    double result = 0.0;
    for (unsigned a = 0; a < 3; a++){
      for (unsigned b = 0; b < 3; b++){
        result += A(a, b) * B(a, b);
      }
    }
    return result;
  }


//norm of a cubic matrix: sqrt(A:A)
  double matrix_frobenius_norm(const oomph::DenseMatrix<double>& A){
    double sum = 0.0;
    for (unsigned i = 0; i < A.nrow(); ++i) {
        for (unsigned j = 0; j < A.ncol(); ++j) {
            sum += A(i, j) * A(i, j);
        }
    }
    return std::sqrt(sum);
  }


  //ordinaroy Euclidean norm of a vector: 
  //||v|| = sqrt( sum_{i=0}^{n-1} v[i]^2 )
  double norm(const oomph::Vector<double>& v){
    double sum = 0.0;
    for (unsigned i = 0; i < v.size(); ++i){
        sum += v[i] * v[i];
      }
    return std::sqrt(sum);
  }


  //determinant of a second-order tensor: |A|
  double determinant_3x3(const Mat3& A){
  		return A(0,0)*(A(1,1)*A(2,2)-A(1,2)*A(2,1))
       		 - A(0,1)*(A(1,0)*A(2,2)-A(1,2)*A(2,0))
           + A(0,2)*(A(1,0)*A(2,1)-A(1,1)*A(2,0));
	}


  //ordinary inverse of a second-order tensor: 
  //computes the inverse of tensor A (A^{-1}), satisfying A * A^{-1} = I.
  //requires A to be non-singular.
  Mat3 inverse_3x3(const Mat3& A){
      double det = determinant_3x3(A);
			if (!std::isfinite(det) || det == 0.0){
      	throw std::invalid_argument("Cannot invert a singular or nonfinite 3x3 matrix.");
    	}
    	Mat3 inverse(3, 3, 0.0);
    	inverse(0,0) = (A(1,1) * A(2,2) - A(1,2) * A(2,1)) / det;
    	inverse(0,1) = (A(0,2) * A(2,1) - A(0,1) * A(2,2)) / det;
    	inverse(0,2) = (A(0,1) * A(1,2) - A(0,2) * A(1,1)) / det;

    	inverse(1,0) = (A(1,2) * A(2,0) - A(1,0) * A(2,2)) / det;
    	inverse(1,1) = (A(0,0) * A(2,2) - A(0,2) * A(2,0)) / det;
    	inverse(1,2) = (A(0,2) * A(1,0) - A(0,0) * A(1,2)) / det;

    	inverse(2,0) = (A(1,0) * A(2,1) - A(1,1) * A(2,0)) / det;
    	inverse(2,1) = (A(0,1) * A(2,0) - A(0,0) * A(2,1)) / det;
    	inverse(2,2) = (A(0,0) * A(1,1) - A(0,1) * A(1,0)) / det;

    	return inverse;
  }


  //symmetric fourth-order identity tensor:
  //Isym_abcd = 0.5 * (delta_ac * delta_bd + delta_ad * delta_bc)
  Mat9 identity_sym(){
    Mat9 I(9, 9, 0.0);
    for (unsigned  a = 0; a < 3; a++){
      for (unsigned  b = 0; b < 3; b++){
        for (unsigned  c = 0; c < 3; c++){
          for (unsigned  d = 0; d < 3; d++){
            const double first_term = (a == c && b == d) ? 1.0 : 0.0;
            const double second_term = (a == d && b == c) ? 1.0 : 0.0;
            I(idx(a, b), idx(c, d)) = 0.5 * (first_term + second_term);
          }
        }
      }
    }
    return I;
  }

  
  //tensor product of identity with itself:
  //(I x I)_abcd = delta_ab * delta_cd
  Mat9 identity_dyad(){
    Mat9 I(9, 9, 0.0);
    for (unsigned  a = 0; a < 3; a++){
      for (unsigned  b = 0; b < 3; b++){
        for (unsigned  c = 0; c < 3; c++){
          for (unsigned  d = 0; d < 3; d++){
            I(idx(a, b), idx(c, d)) = (a == b && c == d) ? 1.0 : 0.0;
          }
        }
      }
    }
    return I;
  }


  //deviatoric fourth-order identity tensor:
  // Idev = Isym - (1/3) * (I x I)
  Mat9 identity_dev(){
    const Mat9 symmetric_identity = identity_sym();
    const Mat9 dyadic_identity = identity_dyad();
    Mat9 result(9, 9, 0.0);
    for (unsigned i = 0; i < 9; i++){
      for (unsigned j = 0; j < 9; j++){
        result(i, j) = symmetric_identity(i, j)
          - (1.0 / 3.0) * dyadic_identity(i, j);
      }
    }
    return result;
  }


  //Spectral decomposition of the symmetric part of tensor X:
  //
  // Xs = sym(X) = V * Lambda * V^T = sum_i (lambda[i] * e_i ⊗ e_i)
  //
  // where:
  // lambda[i] = eigenvalues of Xs (sorted in ascending order)
  // e_i       = corresponding orthonormal eigenvectors
  // column i of V = e_i
  // Lambda    = diagonal matrix of eigenvalues
  //
  //  
  // Algorithm Steps:
  // 1. Symmetrise the input tensor: Xs = sym(X).
  // 2. Initialise the eigenvector matrix V = I.
  // 3. Find the largest off-diagonal component of Xs.
  // 4. Compute and apply a Jacobi rotation to eliminate that component.
  // 5. Update the eigenvector matrix V accordingly.
  // 6. Repeat until convergence or the maximum number of iterations is reached.
  // 7. Extract eigenvalues from the diagonal of the transformed matrix.
  // 8. Sort eigenvalues in ascending order and rearrange the corresponding eigenvectors (columns of V).
  // Note: Throws std::runtime_error if the Jacobi algorithm does not converge.
  void spectral(const Mat3& X, Vec3& lam, Mat3& V){
    check_mat3(X);
    Mat3 eigen_matrix = sym(X);
    lam.resize(3);
    lam.initialise(0.0);
    V = Mat3(3, 3, 0.0);
    for (unsigned a = 0; a < 3; a++){
      V(a, a) = 1.0;
    }
    constexpr unsigned max_sweeps = 50;
    constexpr double relative_tolerance = 1.0e-14;
    double scale = 0.0;
    for (unsigned i = 0; i < 3; i++){
      for (unsigned j = 0; j < 3; j++){
        scale = std::max(scale, std::abs(eigen_matrix(i, j)));
      }
    }
    if (scale == 0.0){
      scale = 1.0;
    }
    bool converged = false;
    for (unsigned sweep = 0; sweep < max_sweeps; sweep++){
      unsigned p = 0;
      unsigned q = 1;
      double largest = std::abs(eigen_matrix(0, 1));
      for (unsigned i = 0; i < 3; i++){
        for (unsigned j = i + 1; j < 3; j++){
          const double off_diagonal = std::abs(eigen_matrix(i, j));
          if (off_diagonal > largest){
            largest = off_diagonal;
            p = i;
            q = j;
          }
        }
      }
      if (largest <= relative_tolerance * scale){
        converged = true;
        break;
      }
      const double app = eigen_matrix(p, p);
      const double aqq = eigen_matrix(q, q);
      const double apq = eigen_matrix(p, q);
      const double tau = (aqq - app) / (2.0 * apq);
      const double sign = tau >= 0.0 ? 1.0 : -1.0;
      const double t = sign / (std::abs(tau) + std::sqrt(1.0 + tau * tau));
      const double c = 1.0 / std::sqrt(1.0 + t * t);
      const double s = t * c;
      for (unsigned k = 0; k < 3; k++){
        if (k == p || k == q){
          continue;
        }
        const double akp = eigen_matrix(k, p);
        const double akq = eigen_matrix(k, q);
        eigen_matrix(k, p) = c * akp - s * akq;
        eigen_matrix(p, k) = eigen_matrix(k, p);
        eigen_matrix(k, q) = s * akp + c * akq;
        eigen_matrix(q, k) = eigen_matrix(k, q);
      }
      eigen_matrix(p, p) = c * c * app - 2.0 * s * c * apq + s * s * aqq;
      eigen_matrix(q, q) = s * s * app + 2.0 * s * c * apq + c * c * aqq;
      eigen_matrix(p, q) = 0.0;
      eigen_matrix(q, p) = 0.0;

      for (unsigned k = 0; k < 3; k++){
        const double vkp = V(k, p);
        const double vkq = V(k, q);
        V(k, p) = c * vkp - s * vkq;
        V(k, q) = s * vkp + c * vkq;
      }
    }
    if (!converged){
      throw std::runtime_error("The Jacobi eigensolver did not converge");
    }
    for (unsigned i = 0; i < 3; i++){
      lam[i] = eigen_matrix(i, i);
    }
    for (unsigned i = 0; i < 2; i++){
      unsigned smallest = i;
      for (unsigned j = i + 1; j < 3; j++){
        if (lam[j] < lam[smallest]){
          smallest = j;
        }
      }
      if (smallest != i){
        std::swap(lam[i], lam[smallest]);
        for (unsigned a = 0; a < 3; a++){
          std::swap(V(a, i), V(a, smallest));
        }
      }
    }
  }


  //reconstruct a tensor from eigenvector matrix V and vector f containing eigenvalues
  //X = V * diag(f) * V^T = sum_i (f[i] * e_i ⊗ e_i)
  Mat3 assemble(const Vec3& f, const Mat3& V){
    check_vec3(f);
    check_mat3(V);
    Mat3 result(3, 3, 0.0);
    for (unsigned i = 0; i < 3; i++){
      for (unsigned a = 0; a < 3; a++){
        for (unsigned b = 0; b < 3; b++){
          result(a, b) += f[i] * V(a, i) * V(b, i);
        }
      }
    }
    return result;
  }


  //for y = ln(x), y'(x) = 1/x, the logarithmic divided-difference coefficient is:
  //
  //theta_ij = (ln(lambda[i]) - ln(lambda[j])) / (lambda[i] - lambda[j]),
  //           if |lambda[i] - lambda[j]| > eps;
  //
  //theta_ij = 1 / lambda[i], otherwise (including i == j).
  //
  // eps = rel_tol * max_k |lambda[k]|
  Mat3 divided_differences_log(const Vec3& lam, const double rel_tol){
    check_vec3(lam);
    if (rel_tol < 0.0){
      throw std::invalid_argument("Relative tolerance must be non-negative");
    }
    for (unsigned i = 0; i < 3; i++){
      if (lam[i] <= 0.0){
        throw std::invalid_argument("The logarithm requires positive eigenvalues");
      }
    }
    Mat3 result(3, 3, 0.0);
    for (unsigned i = 0; i < 3; i++){
      for (unsigned j = 0; j < 3; j++){
        if (i == j){
          result(i, j) =  1.0 / lam[i];
        }
        else{
          const double difference = std::abs(lam[i] - lam[j]);
          const double scale = std::max(std::abs(lam[i]), std::abs(lam[j]));
          if (difference > rel_tol * scale){
            result(i, j) = (std::log(lam[i]) - std::log(lam[j])) / (lam[i] - lam[j]);
          }
          else{
            result(i, j) = 1.0 / lam[i];
          }
        }
      }
    }
    return result;
  }


  //Daleckii–Krein formula for the derivative of a matrix function Y = y(X):
  //
  // (dY/dX)_abcd = sum_{i,j} theta_ij * V(a,i) * V(b,j)
  //                * 0.5 * (V(c,i)*V(d,j) + V(c,j)*V(d,i))
  //
  //for y(X) = ln(X), theta_ij is the logarithmic divided-difference.
  //
  //Therefore: L = d(ln X)/dX;
  //where, L: Fourth-order derivative tensor of the matrix logarithm,
  //mapping an increment in X to an increment in ln(X):
  //delta(ln(X)) = L : delta(X).
  Mat9 isotropic_derivative(const Mat3& theta, const Mat3& V){
    check_mat3(theta);
    check_mat3(V);
    Mat9 result(9, 9, 0.0);
    for (unsigned a = 0; a < 3; a++){
      for (unsigned b = 0; b < 3; b++){
        for (unsigned c = 0; c < 3; c++){
          for (unsigned d = 0; d < 3; d++){
            double value = 0.0;
            for (unsigned i = 0; i < 3; i++){
              for (unsigned j = 0; j < 3; j++){
                const double symmetrised_projector = 0.5 * (V(c, i) * V(d, j) + V(c, j) * V(d, i));
                value += V(a, i) * V(b, j) * theta(i, j) * symmetrised_projector;
              }
            }
            result(idx(a, b), idx(c, d)) = value;
          }
        }
      }
    }
    return result;
  }
} //end of namespace plast