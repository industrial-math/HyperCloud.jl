# Examples

HyperCloud ships with example configurations (standard test problems) covering the built-in equations and the
simulation pipelines.

## Running an example

Pass the example function, uncalled, to a macro:

```julia
using HyperCloud
using PDEStudio
using GLMakie          # or WGLMakie for browser-based rendering

@plot euler_1d_sod     # run (or load from cache) and open the viewer
```

Without a viewer, for example on a cluster:

```julia
using HyperCloud

@sim euler_1d_sod
```

## Available examples

### 1D piston (`euler_1d_piston`)

A wall driven at speed 0.5 into a gas at rest, a `Moving` half space with a slip wall: the shock it drives and the
Rankine–Hugoniot plateau behind it, against the exact `exact_piston` (reference method `:exact_piston`).
300 particles over `[0, 1.5]`, `tmax = 0.3`, MUSCL2 with the VK limiter and MUSCL3 with MOOD U2. Other piston
speeds and face positions: `euler_1d_piston(speed = 0.8, face = 1.2)` (shape and reference together; the shape is a
string, so the speed is part of the parameter hash). See [Walls and Moving Boundaries](@ref).
Because of these keyword arguments the function cannot be passed uncalled to `@sim` or `@plot`: PDEStudioCore's
`to_simulation_config` accepts only functions without arguments. Run its configuration directly,
`run_all_simulations(euler_1d_piston())`, or give the macros a wrapper without arguments:
`piston08() = euler_1d_piston(speed = 0.8)`, then `@plot piston08`.

### 1D Sod shock tube (`euler_1d_sod`)

```@docs
euler_1d_sod
```

The classic Riemann problem for the Euler equations with ``\gamma = 1.4``.

- **Data:** ``(\rho, u, p) = (1, 0, 1)`` for ``x < 0`` and ``(0.125, 0, 0.1)`` for ``x > 0``,
  given to the IC as conservative states. The constants `HyperCloud.SOD_LEFT` and
  `HyperCloud.SOD_RIGHT` (not exported) hold them.
- **Grid:** 330 jittered particles on ``[-0.5, 0.5]``, fixed Dirichlet on the left and outflow
  on the right, `tmax = 0.2`.
- **Methods:** the exact solution, first-order `RK2Upwind1`, `RK2MUSCL2_VK` (Venkatakrishnan
  limiter), and MUSCL with MOOD (`RK2MUSCL2_U2_EPD1`, `RK4MUSCL4_U2_EPD1`, plus the inactive
  `RK2MUSCL2_U2_EPD2` and `RK2MUSCL2_U1_EPD1`).

### 1D kinetic Burgers (`burgers_kinetic`)

```@docs
burgers_kinetic
```

Compares a direct scheme with the kinetic relaxation formulation for Burgers' equation.

- **Data:** a Gaussian pulse (`a = 1`, `width = 1`) on the periodic domain ``[-5, 5]`` with
  300 particles, up to `tmax = 1.0`. The pulse breaks at ``t^* \approx 1.17``, so the run stays
  in the smooth regime where the exact solution is available.
- **Kinetic setup:** speeds ``\pm 2`` from `generate_relax_params(2.0, 1, 1)` and
  ``\epsilon = 10^{-6}``.
- **Methods:** `RK2MUSCL2` (direct) and `ARS222MUSCL2` (kinetic, IMEX).
- **Sweep:** grid seeds `10, 100, 1000, 10000`.

### 1D BGK shock tube (`bgk_1d_sod`)

The [`bgk_1d_sod`](@ref) example solves the Sod problem for the discrete-velocity [BGK model](PDEs/bgk.md) with ``\gamma = 1.4``.

- **Model:** 24 uniform velocity nodes on ``[-6, 6]`` and the Chu-reduced pair ``(f, h)``
  (48 equations); the IC gives the Sod states as Euler variables.
- **Grid:** as `euler_1d_sod` (330 jittered particles, Dirichlet left, outflow right, `tmax = 0.2`), at
  `:Time_CFL => 1.0` (it was 0.2; the [time step of kinetic runs](@ref "Time step of kinetic runs"): at 1.0 the
  error against the exact solution grows by 0.3 %, and the runs are stable up to 1.5 for every ``\tau``).
- **Methods:** `ARS222MUSCL2_VK` and `ARS222MUSCL2_U2_EPD1` (implicit collision), the inactive explicit
  `RK2MUSCL2_VK` (only stable for the larger ``\tau``), against the exact Euler solution
  (`reference = :euler_limit_solution`).
- **Sweep:** relaxation times ``\tau = 10^{-5}, 10^{-3}, 10^{-2}``: the hydrodynamic limit, then
  increasingly viscous and heat-conducting profiles.

### 2D closed BGK cavity (`bgk_2d_cavity`)

```@docs
bgk_2d_cavity
```

The recommended set-up of a closed vessel with diffuse walls: the walls at the default closure and
`:Wall_conservation => :auto` ([Wall conservation](@ref)), which here resolves to mirror hand-back on all four walls.
The scheme keys hand-back needs are written out, so the configuration also runs with `:off` for comparison.

- **Model:** BGK with ``\gamma = 2`` on ``8^2`` velocity nodes, ``\tau = 0.05`` (``Kn \approx 0.05``), IMEX `ARS222`.
- **Walls:** diffuse at ``\theta_w = 1``; the lid is a static wall with the prescribed velocity ``(0.1, 0)`` (Mach
  ``\approx 0.07``), see [Prescribed wall velocity is not wall motion](@ref).
- **Grid:** a ``20 \times 20`` lattice of the unit square, `tmax = 1`. The run stores `:bgk_mass` and `:bgk_mass_drift`;
  the relative mass drift is about ``-5 \cdot 10^{-14}``.

### 2D reservoir channel (`bgk_2d_reservoir_channel`)

```@docs
bgk_2d_reservoir_channel
```

Hand-back walls next to open faces: two chambers joined by a channel of width ``a = 0.4`` through a wall of baffles,
the far faces `FixedDirichlet()` at different densities, all other faces diffuse walls, `:Wall_conservation => :auto`.

- **Model:** collisionless BGK (``\tau = \infty``, explicit `RK2`), ``\gamma = 2``, ``6^2`` velocity nodes.
- **Data:** a smooth density ramp from about 0.54 (left face) to 0.46 (right face): a jump at an open-face/wall corner
  stops hand-back with "emission factor would clip".
- **Grid:** a lattice with ``a/h = 5`` (376 particles), `tmax = 4`. The wall balance is exact, so ``dM/dt`` (from
  `:bgk_mass`) is the net flux through the open faces; relative to the inlet flux it is ``1.6 \cdot 10^{-4}`` at
  ``t = 4`` and falls as the flow settles.

### 2D linear advection (`advection_2d`)

```@docs
advection_2d
```

Transport of a Gaussian pulse along the diagonal.

- **Data:** velocity ``(1, 1)`` on the periodic square ``[-5, 5]^2`` with ``50 \times 50``
  jittered particles, up to `tmax = 10` (one full period in each direction).
- **Methods:** `RK2MUSCL2` against the exact solution from characteristic tracing.
- **Sweep:** grid seeds `10, 100, 1000, 10000`.

## Writing your own

Copy one of the example functions, change the parameters, and run it with `@sim` or `@plot`.
The [Configuration Reference](configuration.md) lists every key. Saving the function as
`my_case.jl` in a folder of the configuration search paths ([`set_config_paths!`](@ref)) lets you call `@sim my_case` from any
session without including the file first.
