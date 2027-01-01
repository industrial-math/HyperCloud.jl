# BGK Equation

[`BGKEquation`](@ref) is a discrete-velocity model of the Bhatnagar–Gross–Krook equation

```math
\partial_t f + \vec v\cdot\nabla_x f = \frac{1}{\tau}\big(\mathcal M[f] - f\big),
```

for the distribution ``f(\vec x, \vec v, t)`` of a gas in ``D`` space dimensions. Its moments
``U = (\rho, \rho\vec u, E)`` are the conservative variables of the Euler equations, which the BGK
solution approaches for ``\tau \to 0``; for ``\tau \to \infty`` every velocity moves freely.

## Velocity space as the state vector

The velocity space is discretised by a tensor grid of `Nv` nodes per direction
([`velocity_grid`](@ref)), and the particle state holds the distribution values at the nodes.
The Chu reduction adds one component per velocity. Everything HyperCloudCore
offers (MUSCL, limiters, MOOD, IMEX, moving grids, the device backends) therefore runs on the BGK
model unchanged. On a moving grid the Rusanov flux of the frame (`ALEFrame`, `LagrangianFrame`) keeps the
per-velocity upwind dissipation, `|v_k − w|` per component (the generic Rusanov of the frame dissipated every
velocity with the largest relative speed and smeared the contact of the Sod on Lagrangian particles).
The macroscopic state is the quadrature sum
``U = \sum_k w_k\,(f_k, \vec v_k f_k, \tfrac12|\vec v_k|^2f_k + h_k)``, with ``h_k = 0`` without the Chu reduction.

Custom `nodes` passed to [`BGKEquation`](@ref) must be strictly increasing, with `weights` in the same order.

Since the state is an `SVector`, its length drives compile time and per-particle cost. The model
keeps it small in three ways:

- **Only `D` velocity directions.** Degrees of freedom beyond the resolved velocity directions (the
  remaining directions of a 3-D gas and internal ones, ``K = 2/(\gamma - 1) - D`` in total) are
  carried by a second distribution ``h = \int \tfrac12|\xi|^2 f\,d\xi`` on the same nodes (a Chu
  reduction). The state is ``f`` for ``\gamma = (D + 2)/D`` (``M = N_v^D``), otherwise ``(f, h)``
  (``M = 2 N_v^D``). A 1-D shock tube with ``\gamma = 1.4`` needs a 1-D velocity grid, not ``N_v^3``
  velocities.
- **Gauss–Hermite nodes** (`:velocity_grid => :gauss_hermite`) integrate polynomials times the
  Gaussian of their scale exactly, so near-equilibrium flows need far fewer nodes than the uniform
  midpoint grid (`:uniform`, the robust choice for strongly non-equilibrium flows).
- **Velocity tables for block kernels.** The host equation keeps the one-dimensional nodes and weights in
  static vectors. Block steppers put the full velocity and weight table on their storage so kernels can read
  each block's nodes by index. The factored Newton fit reads the one-dimensional nodes and weights.

## Collision term

The equilibrium is the conservative discrete Maxwellian of [`equilibrium`](@ref)
(``f_k = \exp(\alpha\cdot\psi_k)`` with ``\psi = (1, \vec v, \tfrac12|\vec v|^2)``, Mieussens'
discrete entropic equilibrium, ``h_k = \tfrac K2\,\hat\theta f_k``): ``\alpha`` is found by a damped
Newton iteration on the convex dual problem, started from the continuous Maxwellian, so the discrete
moments of the equilibrium approach ``U``. An accepted fit conserves mass, momentum and energy to
round-off. The iteration runs inside the kernels.

A fit succeeds when the maximum absolute moment residual in the Newton quadrature, scaled by ``\rho``, ``\rho(|u|+\sqrt{\theta})``
and ``E``, is at most 64 machine epsilons. [`equilibrium`](@ref) returns the best iterate with `ok = false` if
the solver misses that tolerance. A collision with a failed fit contributes zero source and leaves an implicit
stage unchanged. For a mixture this applies to the whole particle collision when any active pair fit fails.
Initialization warns and uses the best iterate for a physical target. Non-physical initial states raise an error.

A mixture run reports the collisions that this switches off: the statistic `sim.stats[:collisions_skipped]` holds, per
snapshot, the number of stored particles (ghosts only if they are stored) whose collision term is zero because the
species' state is not physical or a pair fit fails (the standard and the block form count the same). The count is
evaluated on the host at the stored moments with the test of the explicit term, i.e. without the relaxation of an
implicit stage: it does not count a failure that only the relaxed state of a stage would cause, and it samples the
snapshot times, not every stage. When it is non-zero at any snapshot, the run ends with one warning that names the
largest count and its snapshot time; the usual cause is a velocity grid too narrow for a species (enlarge `vmax` or
refine the grid). Single-gas runs have no such statistic.

The two- and three-dimensional single-gas block collision factors the Newton sums over the tensor velocity grid.
It checks the resulting Maxwellian with the full moment quadrature, with up to two corrections, and falls back
to the full Newton iteration when the factored solve or the check fails. Other summation orders can measure
slightly different residuals. See [`BGKBlockRelaxation`](@ref).

On a finite grid without Chu reduction (``K = 0``), the solver can fit the moments with a non-negative energy
multiplier ``\alpha_E``. Collisions use that discrete equilibrium to conserve mass, momentum and energy.
For initial conditions and walls, a Maxwellian is considered representable only when the moment error is
small and ``\alpha_E < 0``. An initial state requiring a non-negative multiplier triggers the grid warning
even if its moments fit. Wall Maxwellians use only the negative branch.

The relaxation time comes from a [`RelaxationTimeModel`](@ref): constant ([`ConstantRelaxationTime`](@ref),
`Inf` for free transport) or ``\tau = \mu(\theta)/p`` with a power-law viscosity
([`ViscosityRelaxationTime`](@ref)).

With an IMEX tableau the collision is the implicit source [`BGKRelaxation`](@ref). Because it
conserves the moments, the implicit stage equation has the closed-form solution
``f = (f^* + \lambda\,\mathcal M[f^*])/(1 + \lambda)``, ``\lambda = \Delta t\,a_{ii}/\tau``, for any
stiffness, which makes the scheme asymptotic preserving: at ``\tau = 10^{-5}`` the BGK Sod solution
is as close to the exact Euler solution as the Euler scheme itself, and ``\tau = 0``
(``\lambda = \infty``) gives ``\mathcal M[f^*]``. With an explicit tableau the collision becomes
[`ExplicitBGKRelaxation`](@ref) (stable for ``\Delta t \lesssim \tau`` only; ``\tau = 0`` is
rejected with an `ArgumentError`). Negative relaxation times are rejected when the equation is
built.

## Transport

The flux is ``v_{k,d} f_k``. The transport is linear and diagonal, so the Rusanov flux of every
velocity is its exact upwind flux: `RusanovFlux`, `UpwindFlux` and `AlignedRusanovFlux` use the
dissipation ``|v_{k,d}|`` per component instead of the largest node speed for all components (which
smears the slow velocities; on a smooth collisionless wave it costs a factor 2 to 10 in the error).
`max_eigenvalue` is the largest node speed relative to the frame. The tested collisionless runs stayed stable
up to CFL 3.2 in 2-D, 5.7 in 3-D and 1.5 in 1-D. Use 2.5 in 2-D, 4 in 3-D and 1 in 1-D for the configurations
described in [Time step of kinetic runs](@ref).

The PAD of MOOD (`is_admissible`) asks for positive density and temperature; individual ``f_k`` may
dip below zero.

## MOOD for a kinetic model

The state MOOD checks is the distribution: every ``f_k`` (and ``h_k`` of the reduced model) is a
component, 128 of them at ``8^2`` velocities. The criteria written for conservation laws judge a
component against its own magnitude (`:U2`, `:U3`) and take their tolerance from the non-advective
terms of the equation (`:U3`), of which a kinetic model has none: `nonadvective_rate` is zero, the
tails of a distribution are orders of magnitude below its bulk, and both criteria are strict wherever
a component varies. In the Euler limit this costs the smooth flow (the Gresho vortex keeps less of its
kinetic energy, the mode of a Kelvin–Helmholtz layer is suppressed), because one dropped particle runs the first-order kinetic scheme, whose dissipation scales with the
thermal speed and not with the flow speed.

`:MOOD_criterion => :K` (HyperCloudCore's `MOODk`) is the criterion for these models. It judges every
component against itself: a smooth component may leave the range of its stencil by a share of that
range (`:MOOD_relative`, 2 %), by the collision increment of the candidate (`:MOOD_relax`; the
relaxation is no transport) and, where it is constant up to `:MOOD_flat` of the particle's whole
distribution, by that range; a rough component (a jump, a kink such as the head of a rarefaction) has
no tolerance. What is noise is measured against the largest component of the particle's distribution
(over all blocks in the block form and over all devices), so every block uses the scale of the whole
distribution. On the Gresho vortex and the Kelvin–Helmholtz layer in the Euler limit `:K` runs as
the scheme without a criterion, and it keeps the shock tubes bounded; HyperCloudCore's page on
[MOOD](@extref HyperCloudCore Multi-Dimensional-Optimal-Order-Detection-(MOOD)) (`MOODk`) links to the measurements.

Use `:K` with `:MOOD_strategy => :EPD1`. With `:EPD2` every drop lowers the edges two hops away,
which the first-order kinetic scheme does not forgive on a marginally resolved layer: the
Kelvin–Helmholtz mode needs `:MOOD_rough => 16` with `:EPD2`, which in turn lets the head of a rarefaction overshoot.
What counts as rough is a trade-off at a given resolution.

**Criteria to compare against.** HyperCloudCore has the detectors of other a posteriori limiters as criteria, with the
same keys for every model: `:MOOD_before_implicit => true` applies a criterion to the transport part of the candidate,
the distribution without the collision terms of its stage (with `:U1` or `:U2` the check of Willems et al. for the BGK
equation, arXiv:2512.11598; around `:K` the collision increment needs no tolerance), `:MOOD_criterion => :NAD` is the
range-relaxed maximum principle of the subcell limiters (its absolute floor `:MOOD_delta0` has no natural value for a
distribution), and `:SMIN` / `:SPROD` test the entropy of the moments (``\log(p/\rho^\gamma)`` and the entropy per
volume of eMOOD). The first two work per component and run on the block form; the entropy criteria, `:MOOD_shock_only`
and `:MOOD_components` need the whole distribution of a particle and run on the standard form only. The setup of each
paper (for Willems et al.: ``\delta = 10^{-7}`` in 1-D, ARS(2,2,2), their shock tube) is listed in HyperCloudCore's
page "MOOD criteria from the literature".

The parameters are listed in the [configuration reference](../configuration.md) (`:MOOD_relative`,
`:MOOD_relax`, `:MOOD_flat`, `:MOOD_smooth`, `:MOOD_rough`, `:MOOD_curvature_ratio`). The criterion
reads nothing of the model but the state, so it applies to the mixture model as well (its components
are the distributions of all species, the scale that of the particle's largest one).

**At diffuse walls.** In front of a diffuse wall almost every component of the distribution is rough (the emitted values jump against the gas, the mirrored ones kink at the wall), and `:K` has no tolerance for rough components: it lowers the wall layer in nearly every stage. On the He–Ar orifice flow of the mixture model (Tiwari, Klar and Russo's Example 5) that left MOOD behind the limiter. `:MOOD_relative_wall` is the share of its range a rough component may leave it by next to a boundary.

Use `:MOOD_criterion => :K`, `:MOOD_strategy => :EPD1` and `:MOOD_relative_wall => 0.02` together with conservative walls (see [Walls and Moving Boundaries](@ref)): on the orifice the criterion then has half the error of the argon velocity of the limiter, with the content of the vessel kept to 0.1 %. On the ghost states alone the constant lowering of the wall layer is also what limits the wall's mass defect, and the share lets the wall feed the vessel (4 % of its helium). With `:EPD2` the share does not help. Left open: without a limiter the argon temperature undershoots at trace densities next to the wall that faces the vacuum. HyperCloudCore's page "MOOD at Boundaries" links to all runs; [Verification](@ref "BGK models") has the hot-wall tube with the share.

## Configuration

```julia
:PDE_name => :bgk, :PDE_D => 1, :PDE_gamma => 1.4,
:PDE_Nv => 24, :PDE_vmax => 6.0, :PDE_velocity_grid => :uniform,
:PDE_tau => 1e-3,                       # or :PDE_viscosity => μ_ref, :PDE_omega => ω
:sim_func_name => :run_simulation,      # (stored sets: :run_bgk_simulation or another alias; a BGK equation runs BGK)
```

Initial conditions give the macroscopic state ``(\rho, \rho\vec u, E)``, exactly as for an Euler
run with the same ``\gamma``; every particle starts in the discrete Maxwellian of that state. The
stored snapshots are the moments, so BGK and Euler runs can be compared directly
(`:save_relax => true` keeps the distributions). Choose `vmax` so that the Maxwellians of the flow
decay inside the grid (``|u| + 5\sqrt\theta`` or more) and enough nodes to resolve them
(``\Delta v \lesssim \sqrt\theta``).

References: the collisionless model has the exact solution of [`analytic_closure`](@ref)
(each velocity transported, initial data in equilibrium); for small ``\tau`` use
[`euler_limit_solution`](@ref) as the `reference` of a `SimulationConfig` (see the example
`bgk_1d_sod`).

## Cost of the velocity space

The cost per particle grows linearly with ``M`` up to a few hundred equations; in 2-D the per-slot buffers of the scheme
dominate the memory, and the compile time of the first step grows faster than ``M``. The measurements are on the
[Benchmarks](@ref "Cost of the velocity space: measurements") page; beyond a few hundred components use the block form below.

## Walls

`diffuse_wall(θ_w; velocity, accommodation)` is the Maxwell (diffuse) wall, `slip_wall()` the specular one, both
operators of `MirrorBC`; see [Walls and Moving Boundaries](@ref). A gas in equilibrium at the wall temperature is
reflected into itself exactly.

## Block form for large velocity grids

Beyond a few hundred components the `SVector` state is too large (see "Cost of the velocity space" above and HyperCloudCore's
"Block States" page). [`BGKBlocks`](@ref)`(eq, Val(W))` is the same BGK model as a block equation of
HyperCloudCore's block pipeline: the `M` components of the state of `eq` (the `f` values, then the `h` values
of the Chu reduction) split into `M / W` blocks of `W` consecutive components, each transported on its own
with the per-velocity upwind dissipation of its velocities, and the collision couples them through the
moments. [`BGKBlockRelaxation`](@ref) is the collision term in two passes: the reduction over the blocks
of a particle gives the moments, the relaxation time and the exponential parameters ``\alpha`` of the
conservative discrete Maxwellian ([`equilibrium_parameters`](@ref)); the update of a block then evaluates
the Maxwellian component by component ([`equilibrium_component`](@ref)), `f = (f* + λ M) / (1 + λ)` as
for the single state. Nothing of length `M` is ever built. A block run reproduces the `SVector` run
(`BGKRelaxation`, same scheme and tableau) to round-off.

The Maxwellian evaluator sums the terms of each component's exponent in basis order. The sum is the same when
the CPU backend batches the particles or blocks differently.

```julia
eq  = BGKEquation(Val(1), nodes, weights, 1.4, ConstantRelaxationTime(1e-3))    # M = 2 Nv
bk  = BGKBlocks(eq, Val(8))                                                    # blocks of 8 components
pg  = ParticleGrid(geom, (dx,), weight, 8)
bs  = BlockState(bk, pg)
set_initial_conditions!(bs, bk, pg, ic)                                        # the Maxwellian of the macroscopic IC
ts  = BlockTimeStepper(bk, MUSCL(Float64, 1, 8, 2, VenkatakrishnanLimiter(:hard), RusanovFlux()),
                       (BlockSourceTerm(BGKBlockRelaxation(bk)),), IMEX_ARS222_Tableau(Float64))
ts(bk, pg, bs, t, dt)
U = block_moments(bk, bs, i)                                                   # (ρ, ρu, E) of particle i
```

From a configuration, `:PDE_block_width => W` runs the block form (see [`run_bgk_simulation`](@ref); also for a
mixture, [`MixtureBlocks`](@ref) with [`MixtureBlockRelaxation`](@ref): `W` must divide every species' state
length). MUSCL streams its divergence unless `:Scheme_streamed => false`, see [Configuration](../configuration.md).
The snapshots hold the macroscopic moments. `:PDE_devices` splits the blocks over the GPUs of one node, each
holding the whole cloud and a range of blocks. The devices exchange block moments per stage and exchange ghost
rows for walls with a specular component and for gas-temperature walls. Fully diffuse walls at prescribed
temperatures can exchange compact per-ghost sums. See [Fully diffuse walls on split BGK states](@ref).
See HyperCloudCore's `BlockDevices`.
A split run supports moving boundary pieces and free bodies with HyperCloudCore 0.11.2 or later.
Split runs also support pairwise conservative diffuse walls with full accommodation and prescribed static faces.
Adaptivity, a memory limit and active MOOD diagnostics require a single stepper.

The block form refuses `:save_relax`. Its admissibility check uses the summed moments. The entropy criteria,
`:MOOD_shock_only` and `:MOOD_components` require the standard form. With a Lagrangian mover the moving grid runs in
the ALE frame using the mean velocity of the summed moments. Kinetic walls act in two passes
(the zero-flux density of a diffuse wall from all velocities; the specular reflection as the exact node flip where
it applies and as the reflection off the node grid otherwise, as on the single state). Particle adaptivity works
on every block of a whole state. Storage follows the backend, including the collision parameters. `set_memory_limit!` reserves the block stepper and block state, whose state arrays use
`nb` elements per particle. A static grid without adaptivity uses exact buffer sizes from the first CFL calculation.
Initialization copies whole blocks from a host buffer of up to 256 MiB or the size of one block when it exceeds that
target. The block forms give their moments per block (`block_moments(bk, U, b)`, the contribution
of the components a block holds, an `h` value of the Chu reduction included whatever block its `f` value lies in);
HyperCloudCore sums them over the blocks of a particle (on a split state over every device's blocks, then over the
devices), and the collision, the frame velocity and the admissibility finalize the sums.

### Launch width

`:PDE_blocks_per_launch` controls how many blocks a launch of the scheme's pre-pass or flux pass covers.
Each block in a launch needs its own scratch space. HyperCloudCore resolves the default `:auto` when it builds the
block stepper. Core releases with the scratch-based rule start from up to `max(1, 256 ÷ W)` blocks of width `W`.
For 2-D MUSCL of order 1 or 2 (a linear reconstruction basis) and `W = 8`, the rule halves the launch width while it is at least
16 blocks and its gradient scratch is larger than the whole kinetic state. For mixtures, that state includes
the components of every species.

With eight components per block, set `:PDE_blocks_per_launch => 32` to request the previous width.
`:PDE_blocks_per_launch => 0` launches all available blocks at once. The resolved automatic width is computed
at run time, so omitting the key preserves the parameter hash.

## Gas mixtures

[`BGKMixture`](@ref) is the discrete-velocity model of a mixture of ``L`` species with the multi-species
BGK operator of Bobylev, Bisi, Groppi, Spiga and Potapenko (BBGSP),

```math
\partial_t f_s + \vec v\cdot\nabla_x f_s
= \frac{1}{\varepsilon}\,\nu_{ss}\,(n_s M_{ss} - f_s)
+ \frac{1}{\kappa}\sum_{r\ne s}\nu_{sr}\,(n_s M_{sr} - f_s), \qquad s = 1,\dots,L,
```

with the number densities ``n_s``, the collision frequencies ``\nu_{sr} = \lambda_{sr} n_r`` (a symmetric
matrix of constants ``\lambda``: Maxwell molecules), the intra-species Knudsen number ``\varepsilon`` and the
inter-species one ``\kappa``. ``M_{sr}`` is the unit-density Maxwellian of species ``s`` (mass ``m_s``) at the
mixture velocity ``\vec U_{sr} = (1 - a_{sr})\vec U_s + a_{sr}\vec U_r`` and temperature
``T_{sr} = (1 - b_{sr}) T_s + b_{sr} T_r + \gamma_{sr}|\vec U_s - \vec U_r|^2/k_B`` with
``a_{sr} = m_r/(m_s + m_r)``, ``b_{sr} = 2 a_{sr} m_s/(m_s + m_r)`` and ``\gamma_{sr} = m_s a_{sr}^2/n_{\mathrm{dof}}``
(``n_{\mathrm{dof}} = D + K``, 3 for a monatomic gas): the choice for which the operator conserves every species'
number density and the total momentum and energy.

- **One state, species blocks.** Every species is a [`BGKEquation`](@ref) on its own velocity grid (a light
  species needs a wider one; the Chu reduction and the node tables are per species), with the thermal speed
  ``\theta_s = k_B T_s/m_s`` as its temperature. The particle state is the concatenation of the species'
  states, ``M = \sum_s M_s``, and the transport stays diagonal, so the flux, the per-velocity Rusanov
  dissipation (static and in the moving frames, which move with the mass-averaged mixture velocity), MOOD and
  the walls (`slip_wall()` species by species, `diffuse_wall(T_w)` at the thermodynamic wall temperature,
  emitting species ``s`` at ``k_B T_w/m_s``) carry over from the single gas. The macroscopic state of
  [`moments`](@ref) is the species' number moments ``(n_s, n_s\vec u_s, e_s)`` one after the other
  (``L(D + 2)`` numbers; [`mixture_state`](@ref) builds it from ``n_s``, ``\vec u_s``, ``T_s``,
  [`species_primitives`](@ref) reads it back, [`mixture_moments`](@ref) gives ``(\rho, \rho\vec U, E)``).
- **Collision step.** [`MixtureRelaxation`](@ref) solves the implicit stage equation in closed form, as the
  relaxation step of the paper: the species densities are invariant, so ``\nu_{sr}`` is known; the species
  velocities and temperatures after the stage come from two ``L \times L`` symmetric positive definite
  systems (the graph Laplacians of ``d_{sr} = \lambda_{sr} n_s n_r m_s m_r/(m_s + m_r)`` and of
  ``c_{sr} = n_{\mathrm{dof}} k_B \lambda_{sr} n_s n_r m_s m_r/(m_s + m_r)^2``, the latter with the exchanged
  kinetic energy on the right-hand side), which conserve the totals exactly; the Maxwellians are then the
  conservative discrete equilibria of each species at those values (discrete moments exact, so the
  moment correction of the paper is not needed), and
  ``f_s = (f_s^* + \Delta t\,a_{ii}\sum_r (\nu_{sr}/\varepsilon_{sr})\,n_s M_{sr}) / (1 + \Delta t\,a_{ii}\sum_r \nu_{sr}/\varepsilon_{sr})``.
  Exact for any stiffness in ``\varepsilon`` and ``\kappa`` (asymptotic preserving); with an explicit tableau
  [`ExplicitMixtureRelaxation`](@ref). The conservation and consistency checks are on the
  [Verification](@ref "BGK models") page.
- **Units.** ``m_s``, ``k_B`` and ``\lambda`` are plain numbers. Dimensionless problems use ``k_B = 1``;
  with the molar masses in g/mol as ``m_s`` and ``k_B = R = 8.3145`` temperatures are in kelvin and velocities
  in units of ``\sqrt{1000}\,\mathrm{m/s} \approx 31.6\,\mathrm{m/s}`` (He–Ar: ``\lambda_{11} = 19.96``,
  ``\lambda_{12} = 1.153``, ``\lambda_{22} = 17.52``).

For `L` species, `:PDE_lambda` accepts an `L × L` matrix or a tuple of `L` rows with `L` entries each.

```julia
:PDE_name => :bgk_mixture, :PDE_D => 1,
:PDE_masses => (4.0, 40.0), :PDE_lambda => [19.96 1.153; 1.153 17.52], :PDE_kB => 8.3145,
:PDE_epsilon => 1e-3, :PDE_kappa => 1e-3,
:PDE_Nv => 30, :PDE_vmax => (125.0, 60.0),       # one velocity grid per species
:sim_func_name => :run_simulation,
```

Initial conditions give the species' number moments, e.g. `:IC_uL => Tuple(mixture_state(eq, n, u, T))`;
the stored snapshots are the species' number moments. The state length grows with the number of species
and their grids (two species with 30² nodes and the Chu reduction are 3600 components per particle, far
beyond the measured range of the [Benchmarks](@ref "Cost of the velocity space: measurements")): start with 1-D problems and measure.

## API

```@docs
BGKEquation
HyperCloudCore.is_admissible(::BGKEquation{D, M, T}, ::State{M, T}) where {D, M, T}
HyperCloudCore.specific_entropy(::BGKEquation{D, M, T}, ::State{M, T}) where {D, M, T}
HyperCloudCore.entropy_density(::BGKEquation{D, M, T}, ::State{M, T}) where {D, M, T}
HyperCloudCore.shock_sensor(::BGKEquation{D, M, T}, ::State{M, T}, ::Any) where {D, M, T}
velocity_grid
num_velocities
velocity_node
moments
equilibrium
euler_limit
RelaxationTimeModel
ConstantRelaxationTime
ViscosityRelaxationTime
relaxation_time
BGKRelaxation
ExplicitBGKRelaxation
equilibrium_parameters
equilibrium_component
BGKBlocks
HyperCloudCore.block_moments(::BGKBlocks{D, W, T}, ::State{W, T}, ::Int) where {D, W, T}
BGKBlockRelaxation
ExplicitBGKBlockRelaxation
MixtureBlocks
species_of_block
HyperCloudCore.block_moments(::MixtureBlocks{D, W, T, NB, L}, ::State{W, T}, ::Int) where {D, W, T, NB, L}
HyperCloud.species_block_moments
MixtureBlockRelaxation
ExplicitMixtureBlockRelaxation
BGKMixture
HyperCloudCore.is_admissible(::BGKMixture{D, M, T}, ::State{M, T}) where {D, M, T}
num_species
species_moments
mixture_moments
species_primitives
mixture_state
MixtureRelaxation
ExplicitMixtureRelaxation
run_bgk_simulation
euler_limit_solution
bgk_1d_sod
```
