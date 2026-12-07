# PDE Architecture & Exact Solutions

Every equation is a struct subtyping
[`HyperbolicPDE{D, M, T}`](@extref HyperCloudCore HyperCloudCore.HyperbolicPDE), where `D` is the
spatial dimension, `M` the number of variables and `T` the floating-point type. The numerical
schemes only access an equation through a small set of functions, so new physics plugs in without
touching the solver. The full contract, including which scheme needs which method, is
HyperCloudCore's [API Contracts](@extref HyperCloudCore A-new-PDE-(HyperbolicPDE{D,-M,-T})).

## Equation interface

| Function | Required | Returns |
|:---------|:---------|:--------|
| `flux(eq, U)` | yes | `Flux{D, M, T}`: the physical flux ``F_d(U)`` for every direction `d`. |
| `max_eigenvalue(eq, U, d)` | yes | Largest absolute wave speed in direction `d` (used for the CFL step and Rusanov flux). |
| `prim2cons(eq, V)`, `cons2prim(eq, U)` | yes | Conversion between primitive and conservative variables (identity for scalar laws). |
| `velocity(eq, U, d)` | upwind schemes, WENO, `UpwindFlux` | Flux Jacobian ``\partial F_d / \partial U`` as an `M × M` static matrix. |
| `fluid_velocity(eq, U)` | Lagrangian grid movers | Velocity the particles move with, a `Space{D, T}`. |
| `is_admissible(eq, U)` | optional | Physical admissibility for MOOD (default: all components finite). |
| `nonadvective_rate(eq, U, G)`, `state_scale(eq, U)` | optional | What the equation does to a state besides transporting it, and the scale of each component: the tolerance of the `MOODu3` criterion (defaults: zero, `abs.(U)`). |
| `max_eigenvalue(eq, U, d, shift)` | optional | Exact relative wave speed on moving grids. |
| `kinetic_wave_speed(eq, d, k)` | kinetic systems | Speed of kinetic variable `k` in direction `d`. |
| `analytic_closure(eq, ic, geom)` | optional | Exact solution, see below. |

The functions run inside the time step, on a GPU as device code, so they have to follow
HyperCloudCore's [rules for kernel bodies](@extref HyperCloudCore Rules-for-kernel-bodies).
Import them from HyperCloudCore before adding methods (`import HyperCloudCore: flux, max_eigenvalue`).

A builder method makes the equation available from configurations:

```julia
function HyperCloud.build_equation(::Val{:my_pde}, pde_conf::Dict, context::Dict)
    T = context[:T]::DataType
    return MyPDE{pde_conf[:D], T}()
end
```

## Representations

Equations carry a representation tag, a subtype of `EquationRepresentation`, and methods such as
`flux` and `max_eigenvalue` dispatch on it. `Conservative` is the conservative form and the only
one implemented. `NCRepresentation` is the abstract type reserved for non-conservative (e.g.
primitive) forms; no concrete subtype exists yet, so `parse_representation` accepts only
`:representation => :conservative` and raises an `ArgumentError` for `:primitive`, `:lagrangian`
or any other name.

## Exact solutions

[`analytical_solution`](@ref) builds the equation, domain and initial condition from a
configuration and calls [`analytic_closure`](@ref). The result is a closure

```julia
exact = analytical_solution(params)
exact(SVector(x..., t))   # -> State{M}
```

that evaluates the exact solution at any spacetime point. It is used as the reference for
error statistics and plots. The reference is computed in `params[:real_type]` (default
`Float64`), independently of the simulation precision.

Exact solutions currently available:

| Equation | Initial condition | Dimension |
|:---------|:------------------|:----------|
| `LinearAdvection` | any | any `D` (commuting velocity matrices) |
| `BurgersEquation` | `Riemann`, `SRiemann` | any `D` |
| `BurgersEquation` | `Gauss` | any `D`, before the breaking time |
| `BurgersEquation` | `Box` | 1D |
| `EulerEquation` | `Riemann` | 1D |
| `BGKEquation`, collisionless (`:PDE_tau => Inf`) | any | any `D` (free transport of every velocity, wrapped on periodic axes) |

Other combinations fall back to a warning. Burgers returns the initial condition (exact only
at `t = 0`); every other equation returns `nothing`, also the BGK equation with a finite relaxation
time (compare it with [`euler_limit_solution`](@ref) for small ``\tau``).

To add an exact solution, add a method for your combination:

```julia
function HyperCloud.analytic_closure(eq::MyPDE{D, T}, ic::Gauss, geom::GeometricDomain) where {D, T}
    # precompute everything that does not depend on (x, t) here
    return function (st::SVector)
        t = T(st[end])
        x = SVector{D, T}(ntuple(d -> T(st[d]), Val(D)))
        # ...
        return State{1, T}(u)
    end
end
```

`geom` gives access to the domain bounds (`geom.mins`, `geom.maxs`) and periodicity
(`geom.is_periodic`).

## API

```@docs
analytical_solution
analytic_closure
EquationRepresentation
```
