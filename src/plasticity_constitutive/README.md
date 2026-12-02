# Elastoplastic Constitutive Law

A C++ constitutive-material implementation for small-strain and finite-strain
elastoplasticity. It is designed to be called by a separate element class at each integration point.

The current material model combines isotropic Hencky elasticity, associative
von Mises (J2) plasticity, and monotonic isotropic hardening. The finite-strain
formulation uses a multiplicative plastic state and logarithmic elastic strain.

**Author:** @shiwamardokh

## Finite-strain stress and tangent agreement

The second Piola-Kirchhoff stress is obtained from the Kirchhoff stress as

$$
S_{AB}=F^{-1}_{Ai}\,\tau_{ij}\,F^{-T}_{jB},
\qquad\text{or, in matrix form,}\qquad
\mathbf{S}=\mathbf{F}^{-1}\boldsymbol{\tau}\mathbf{F}^{-T}.
$$

The spatial tangent conversion first forms

$$
c_{\tau\,ijkl}=J\,a_{ijkl}-\delta_{ik}\tau_{jl},
\qquad J=\det(\mathbf{F}),
$$

then pulls it back to the material configuration:

$$
\mathbb{C}_{ABCD}
=2\frac{\partial S_{AB}}{\partial C_{CD}}
=F^{-1}_{Ai}\,F^{-1}_{Bj}\,F^{-1}_{Ck}\,F^{-1}_{Dl}\,
  c_{\tau\,ijkl}.
$$

Here $\mathbf{C}=\mathbf{F}^{T}\mathbf{F}$ is the right Cauchy-Green
deformation tensor, and $(\mathbb{C}\$ denotes the fourth-order material
tangent returned in `C_mat`. Thus, the conversion implemented by
`to_second_piola_kirchhoff` uses the convention
$(\mathbb{C}=2\,\partial\mathbf{S}/\partial\mathbf{C}\$.

The element-side convention must be matched explicitly:

- If the element expects
  $(\mathbb{C}=2\,\partial\mathbf{S}/\partial\mathbf{C}\)$, use `C_mat` as
  returned (currently the code returns `C_mat`).
- If it expects
  $(\partial\mathbf{S}/\partial\mathbf{C}\)$, use
  $\mathbb{C}/2\)$ instead.

In Cartesian coordinates oomph-lib's deformed metric $(\mathbf{G}\)$ equals
&(\mathbf{C}\)$. Therefore, for the convention returned here,

$$
\frac{\partial\mathbf{S}}{\partial\mathbf{G}}
=\frac{1}{2}\mathbb{C}.
$$

## Constitutive interface

The main interface is declared in `plastic_constitutive_law.h`.

### Finite strain

```cpp
std::vector<double> state_n;
std::vector<double> state_np1;
plast::Mat3 tau(3, 3, 0.0);
plast::Mat9 spatial_tangent(9, 9, 0.0);

plast::initial_state_finite(state_n);
bool ok = law.compute_response(
    F, state_n, tau, state_np1, spatial_tangent);
```

`F` is the current deformation gradient. On success, the method returns
Kirchhoff stress, an updated state, and the spatial tangent. The finite-strain
state stores the symmetric components of $(C_p^{-1}\)$, followed by accumulated
equivalent plastic strain $(\bar\varepsilon_p\)$.

### Small strain

```cpp
std::vector<double> state_n;
std::vector<double> state_np1;
plast::Mat3 sigma(3, 3, 0.0);
plast::Mat9 material_tangent(9, 9, 0.0);

plast::initial_state_small(state_n);
bool ok = law.compute_response_small(
    strain, state_n, sigma, state_np1, material_tangent);
```

The small-strain state stores the symmetric components of plastic strain
$(\varepsilon_p\)$, followed by accumulated equivalent plastic strain
$(\bar\varepsilon_p\)$.

Both state layouts contain seven values: three diagonal tensor components,
three off-diagonal components, and one scalar hardening variable. The state
packing and initialization helpers are declared in `plastic_state.h`.

The element should retain its committed state and only adopt `state_np1` when
the corresponding global step is accepted. A failed trial response returns
`false` in the constitutive wrappers. The flattened tangent component index is
`idx(i, j) = 3*i + j`.

## Element integration point

The element meets this constitutive law inside its integration-point (Gauss
point) loop. After computing the kinematics for a point, it passes the current
deformation gradient and that point's committed state to `compute_response`
for finite strain, or passes the strain and state to `compute_response_small`
for small strain. It then uses the returned stress and tangent in that point's
internal-force/residual and stiffness contributions. If the element formulation
expects second Piola-Kirchhoff stress and a material tangent, it converts the
finite-strain outputs with `to_second_piola_kirchhoff` before assembly.

Keep a separate seven-value state per integration point. Treat each returned
`state_np1` as trial state: commit it only when the element/global solution step
is accepted, and discard it if the step is rejected.

### Return-map selection

`ReturnMapOptions::force_general` defaults to `false`. For a plastic von Mises
step with isotropic elasticity, the radial return is selected unless
`force_general` is `true`. Setting it to `true` runs the general Newton method
instead. Elastic trial states are accepted by the elastic predictor and do not
enter either plastic solver.

## Material scope and assumptions

- The implemented yield surface is von Mises/J2, with associative flow.
- Hardening is isotropic and intended to be monotonic. Softening and
  non-monotonic hardening are not supported by the radial-return bracket
  assumptions.
- The finite-strain implementation uses isotropic Hencky elasticity and the
  multiplicative plastic state $(C_p^{-1}\)$. Its return map operates on elastic
  logarithmic strain.
- The general Newton method is a general solver structure for smooth yield
  criteria, but that does not make arbitrary non-coaxial finite-strain models
  supported. Such models require their own finite-strain kinematics and
  constitutive derivation.
- The element-side integration and its tangent convention must match the
  selected response API. The optional `to_second_piola_kirchhoff` conversion is
  provided for elements that require PK2 stress and material tangent.

## Source layout

| Files | Responsibility |
| --- | --- |
| `plastic_constitutive_law.h/.cc` | Small- and finite-strain response interfaces and tangent conversions |
| `return_map.h/.cc` | Elastic predictor, radial return, general Newton solve, and consistent tangents |
| `elastic_law.h/.cc` | Isotropic Hencky elastic stress and modulus |
| `yield_criterion.h/.cc` | Von Mises equivalent stress, flow direction, and its derivative |
| `hardening_law.h/.cc` | Linear, Voce, and Swift hardening |
| `plastic_state.h/.cc` | State layout, packing, unpacking, and initialization |
| `plasticity_tensor.h/.cc` | Tensor utilities and spectral/matrix-function operations |

