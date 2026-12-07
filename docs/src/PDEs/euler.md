# Euler Equations

`EulerEquation{D, M, T, R}` implements the compressible Euler equations for an ideal gas in
``D`` dimensions, with conservative variables ``U = (\rho, \rho\vec u, E)`` and ``M = D + 2``:

```math
\begin{aligned}
\partial_t \rho + \nabla\cdot(\rho\vec u) &= 0,\\
\partial_t (\rho\vec u) + \nabla\cdot(\rho\vec u\otimes\vec u + p I) &= 0,\\
\partial_t E + \nabla\cdot\big(\vec u\,(E + p)\big) &= 0,
\end{aligned}
\qquad
E = \frac{p}{\gamma - 1} + \frac{1}{2}\rho\lVert\vec u\rVert^2 .
```

In a configuration: `:PDE_name => :euler, :PDE_D => D, :PDE_gamma => 1.4`. Initial states are
given as conservative variables.

## Implementation

- **Construction.** `EulerEquation(Val(D), T, gamma, rep)` sets `M = D + 2`. `rep` is the
  representation tag (default `Conservative()`).
- **Variables.** `prim2cons` maps ``(\rho, \vec u, p) \mapsto (\rho, \rho\vec u, E)``. `cons2prim`
  is its inverse and floors density and pressure at ``10^{-9}``.
- **Flux.** Defined for the `Conservative` representation.
- **Wave speed.** `max_eigenvalue` returns ``|u_d| + c`` with ``c = \sqrt{\gamma p / \rho}``, using
  a ``10^{-9}`` floor on density and pressure. For `Conservative` it expects conservative
  variables; for an `NCRepresentation` it expects primitive variables.

- **Admissibility.** [`is_admissible`](@ref) accepts finite conservative states with positive
  density and pressure. MOOD flags every candidate that fails it, whatever its criterion says
  (HyperCloudCore's [PAD](@extref HyperCloudCore Physical-admissibility-detection-(PAD))).
- **What the equations do besides transport.** `nonadvective_rate` returns the magnitudes of the compression and
  pressure terms, ``\rho\,\nabla\!\cdot u``, ``m\,\nabla\!\cdot u + \nabla p`` and
  ``(E + p)\,\nabla\!\cdot u + u\cdot\nabla p``, from the gradient of the conserved state, and `state_scale` the scales
  ``\rho``, ``\sqrt{2\rho E}`` (every momentum component) and ``E``. HyperCloudCore's `MOODu3` criterion
  (`:MOOD_criterion => :U3`) relaxes the discrete maximum principle by these terms where the flow is smooth: by the
  truncation error of ``\nabla\!\cdot u``, by the pressure force at a growing extremum, and by nothing at a contact
  discontinuity, where ``u`` and ``p`` are uniform and the terms vanish to round-off. Next to a jump of any component
  it allows no tolerance. With `:U2` a smooth vortex or shear layer is dissipated at first order (the Gresho vortex, the
  Kelvin–Helmholtz layer); with `:U3` it runs as without a criterion, and shocks and contacts stay bounded. A sharp slip
  line does not overshoot at the layer either; the velocity excess of a few percent that such a case shows on an
  irregular cloud lies in the plateaus: acoustic waves that the sharp initial jump emits, which `:U3` leaves alone as
  resolved waves (see [MOOD](@extref HyperCloudCore Multi-Dimensional-Optimal-Order-Detection-(MOOD)) in
  HyperCloudCore).
- **Entropy and shock sensor.** `specific_entropy` is ``\log(p/\rho^\gamma)``, `entropy_density` is
  ``-\rho \log\bigl(p / ((\gamma - 1)\rho^\gamma)\bigr)`` and `shock_sensor` returns
  ``(\nabla\!\cdot u,\ \sum_d |\partial_d p| / p)`` from the gradient of the conserved state. They serve HyperCloudCore's
  comparison criteria: the minimum principle of the specific entropy (`:MOOD_criterion => :SMIN`), the entropy-production
  indicator of eMOOD (`:SPROD`), and the compressibility–shock detection of GP-MOOD, which asks a criterion only inside
  shocks (`:MOOD_shock_only => true`). The range-relaxed maximum principle of the subcell limiters is `:NAD`, on the
  conserved or the primitive variables (`:MOOD_primitive`), and `:MOOD_components` restricts a criterion to some of
  them. See the [configuration reference](../configuration.md) for their keys and HyperCloudCore's page
  "MOOD criteria from the literature" for the setup of each paper.
- **Moving grids.** `fluid_velocity` returns ``\vec u``, so the Lagrangian movers work.

## Exact solution: 1D Riemann problem

For `Riemann` initial data in 1D the closure computes the exact solution (e.g. for the Sod
shock tube):

1. **Star pressure.** ``p^*`` is found with Newton's method on the pressure function, using a
   finite-difference derivative and a tolerance relative to the data,
   ``|f(p^*)| \le 16\,\varepsilon\,(|u_L| + |u_R| + c_L + c_R)`` with the machine epsilon ``\varepsilon`` of the float
   type. This gives ``u^*``.
2. **Wave types.** Each outer wave is a shock if ``p^* > p_{L/R}``, otherwise a rarefaction.
3. **Evaluation.** At a point ``(x, t)`` the closure selects the region by the similarity
   variable ``(x - x_0)/t``: outer state, rarefaction fan, star state left or right of the
   contact. It returns conservative variables.

If the normal points in ``-x``, the problem is solved in the mirrored frame, so both
orientations of the same data give the same solution.

**Vacuum generation.** If the pressure positivity condition fails,
``2(c_L + c_R)/(\gamma - 1) \le u_R - u_L`` (Toro, Sec. 4.6), the two rarefactions do not meet: the
solution is the left fan up to its tail ``u_L + 2c_L/(\gamma - 1)``, vacuum (``\rho = p = 0``, zero
momentum) up to ``u_R - 2c_R/(\gamma - 1)``, and the right fan beyond. Close to this limit ``p^*`` is
floored at ``\varepsilon \min(p_L, p_R)``. Initial states that are already vacuum (``\rho_{L/R} = 0``) are not handled.

## Walls

`slip_wall()` is the reflecting wall (`MirrorBC` with the `SlipWall` operator: velocity reflected relative to the
wall, which may move; density and pressure of the mirrored state, corrected at an accelerating, rotating or curved
wall). See [Walls and Moving Boundaries](@ref) for the ghost state, the measured shock reflection and the piston.

## API

```@docs
EulerEquation
HyperCloudCore.is_admissible(::EulerEquation{D, M, T, <:Conservative}, ::State{M, T}) where {D, M, T}
HyperCloudCore.nonadvective_rate(::EulerEquation{D, M, T, <:Conservative}, ::State{M, T}, ::Any) where {D, M, T}
HyperCloudCore.state_scale(::EulerEquation{D, M, T, <:Conservative}, ::State{M, T}) where {D, M, T}
HyperCloudCore.specific_entropy(::EulerEquation{D, M, T, <:Conservative}, ::State{M, T}) where {D, M, T}
HyperCloudCore.entropy_density(::EulerEquation{D, M, T, <:Conservative}, ::State{M, T}) where {D, M, T}
HyperCloudCore.shock_sensor(::EulerEquation{D, M, T, <:Conservative}, ::State{M, T}, ::Any) where {D, M, T}
```
