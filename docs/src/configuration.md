# Configuration Reference

A simulation is described by one flat `Dict{Symbol, Any}`. Keys are grouped into namespaces
by prefix: `:Grid_Ns` belongs to the `Grid` namespace and reaches the builder as `:Ns`
(see [`extract_namespace`](@ref)). Keys without a prefix are global.

Most namespaces configure numerical components of HyperCloudCore; their builders and defaults
are documented in HyperCloudCore's [Config-Driven Builders](@extref HyperCloudCore Config-Driven-Builders).

A method dictionary (for example from [`create_method`](@ref)) is merged on top of the shared
parameters, so any key below may appear in either place.

## Global keys

| Key | Default | Meaning |
|:----|:--------|:--------|
| `:sim_func_name` | — | The solver PDEStudioCore runs, by name (part of the parameter hash): `:run_simulation` for new configurations. Stored parameter sets name its aliases `:run_direct_simulation`, `:run_kinetic_simulation` or `:run_bgk_simulation` (also set by `create_method`); every name runs what the parameters describe (a BGK equation, a `Kinetic` namespace, or the PDE itself; `:run_direct_simulation` ignores the `Kinetic` namespace, as it always did), see [`run_simulation`](@ref). |
| `:tmax` | — | Final time. `:Time_tmax` overrides it. |
| `:snapshots` | — | Number of output intervals (≥ 1); `snapshots + 1` states are stored, including `t = 0`. |
| `:remove_ghosts` | `true` | Drop boundary/ghost particles from the stored snapshots. |
| `:snapshot_fields` | `(:volumes, :particle_orders)` | Per-particle arrays of the grid stored with every snapshot as statistics (`:volumes`, `:particle_orders`, `:neighbor_counts`, `:is_boundary`, `:tags`, `:wall_distances`, see [`snapshot_field`](@ref)); a name, a tuple or a vector; `()` stores none. Runs that save the full kinetic states (`:save_relax`) store none by default. |
| `:patch_loads` | `()` | Static tagged patch loads at snapshot times, including runs that remove ghosts from the stored snapshots. Pass a dictionary keyed by boundary tag with `:facets` (centroid, unit normal out of the fluid, length or area), and optional `:center`, `:fit_degree` (0 or 1), and `:reference_pressure`. Julia callers may also pass `PatchLoad` objects to `solve_equation`. |
| `:T` | `Float64` | Floating-point type of the simulation. |
| `:real_type` | `Float64` | Floating-point type of the exact reference (`analytical_solution`). |
| `:save_relax` | `false` | Store the raw kinetic variables instead of macroscopic moments. Available for kinetic relaxation and the standard BGK form. |
| `:Wall_conservation` | `:off` | BGK runs: a closure for every diffuse wall left at the default (`diffuse_wall(Tw)`), see [Wall conservation](@ref). `:off` (also without the key): the walls as given, nothing changes. `:auto`: mirror hand-back where the run allows it, otherwise the pair closure or mirror-only, with a log line naming the reason. `:strict`: hand-back with the projected plain weights, or an error (no fallback). Both store the `:bgk_mass` statistics when the volumes are stored. |
| `:Wall_conservation_max_rows` | `200000` | With `:Wall_conservation => :auto`: the plain rows up to which the switch projects the plain weights (`Inf`: always; in every dimension). An error with `:off`; `:strict` projects whenever it closes walls, without a limit. A user-set `:Scheme_conservative_plain_weights` is kept under `:auto` (`true` projects whatever the limit, `false` does not project); `:strict` refuses `false`. |

For example, measure the fluid force on tag 1 of a 1-D domain with
`:patch_loads => Dict(1 => Dict(:facets => [((0.0,), (-1.0,), 1.0)]))`.
Read the time series from `sim.stats[:patch_1_fx]`. In 2-D the additional statistics
are `:patch_1_fy` and `:patch_1_torque`. In 3-D the force has three components and torque
uses `:patch_1_tx`, `:patch_1_ty` and `:patch_1_tz`. Loads use the stored state and its ghosts
at the snapshot time, including the initial-condition ghosts at time zero. Every facet
requires support from ghosts of its tag. Checkpoint resumes require the same patch
definitions and restore the saved load series. The generated output names are reserved
when requesting snapshot fields together with patch loads. Like the body
statistics, each scalar load component is broadcast across the stored state components.

## Wall conservation

A closed vessel conserves mass to round-off only with a closing wall on every wall tag and a matching set-up (see
[Which wall closure?](@ref)). `:Wall_conservation => :auto` does this in one key. The **eligible walls** are the diffuse
walls left at the default (`diffuse_wall(Tw)`, i.e. `conservative = false`, also written out); walls with an explicit
closure stay as they are (`conservative = true`, `:mirror_handback`, and `:mirror_only`, the way to keep a mirror-only
wall under the switch). All decisions are made once before the first step: the global exclusions before the grid, the
walls on the active tags (the tags of the boundary particles) after it; a tag no particle uses does not matter.

1. **Mirror hand-back** (`conservative = :mirror_handback`) when the run is in its scope: single-gas BGK, static
   geometry and cloud, walls with full accommodation and a fixed temperature on the active tags, other active tags only
   open faces (`FixedDirichlet()`, `OutflowBC()`), MUSCL2 streamed, Rusanov or AlignedRusanov, MLS volumes, MOOD off, one
   device, no `:Boundary_open_flow`, no adaptivity. Closed vessel: mass drift at round-off; with open faces the wall
   balance is exact and the total mass follows the flux through the open faces.
2. Otherwise the **pair closure** (`conservative = true`) where HyperCloudCore accepts it, with plain weights where they
   apply, and a warning that names why hand-back was not used: the pair closure balances the wall pairs but biases the
   tangential wall momentum (in the operator test of "Which wall closure?", about +39 % wall drag with gas flowing along
   a wall at rest; at a sliding lid it can also mispredict the wall shear). Typical reasons: MOOD on, a
   mixture, moving walls, a `:PDE_devices` split, a user-set key below. In 1-D, where there is no tangential bias, the
   line is an info when no wall stays mirror-only.
3. Otherwise **mirror-only**, with the reason per tag in the same line: a moving cloud (`:Grid_mover`: no wall faces),
   no wall faces in the scheme, accommodation below 1, a `:gas` wall with a velocity field, the open-flow force tag, and
   on a state split over devices a `:gas` wall or a wall on a moving piece (their emission is local, which HyperCloudCore
   refuses across parts). Walls you set to `conservative = true` yourself keep HyperCloudCore's errors for these cases.

With shared emission (`:Flux_shared_wall_tags`) hand-back does not apply, and the fallback leaves `:gas` walls
mirror-only (HyperCloudCore refuses local closing faces in that mode); a `:gas` wall you set to `conservative = true`
keeps HyperCloudCore's error.

`:Wall_conservation => :strict`: for the eligible walls, hand-back with the projected plain weights (no row limit), or
an error naming the reason (no fallback, also not for shared emission). It refuses a user-set
`:Scheme_conservative_plain_weights => false`. With no eligible wall on an active tag (every diffuse wall has an explicit
closure, or the default walls have no boundary particle, e.g. on a periodic axis) there is nothing to close, in both
modes: one info line says so and the run uses the walls as given.

Where the user did not set them, the switch sets `:Grid_volumes => :mls`, `:Scheme_name => :MUSCL`, `:Scheme_order => 2`,
`:Scheme_streamed => true`, `:Flux_name => :Rusanov` (the summary line lists what it set). `:MOOD_criterion` is left as
given (its default is `:none`). A user-set value that excludes hand-back (e.g. `:Grid_volumes => :shepard`, MOOD on)
makes `:auto` fall back and `:strict` fail. These keys are set in the run's copy of the parameters: the stored
parameters, and so the hash, are the ones given.

**Plain weights.** On non-lattice clouds hand-back needs the projected plain weights
(`:Scheme_conservative_plain_weights`) for round-off conservation: without them the sampled 25 % jittered clouds had a
plain-pair defect of about 0.14 and leaked mass. The switch projects them up to `:Wall_conservation_max_rows` plain rows
(default `2e5`, in every dimension); a user-set `true` is kept (and reported with its rows and time), a user-set `false`
too under `:auto`. The rows are counted before the flux is built from the grid's neighbour lists, as HyperCloudCore
assigns them: the interior particles outside the three rings next to the closing walls. Measured projection times on
25 % jittered 3-D clouds (3 threads): 1.2 s at 9.3e3 rows, 36 s at 5.1e4 and 311 s at 1.5e5 rows (a lattice is much
cheaper); a least-squares fit of log time against log rows through these points has the exponent 2.0 and extrapolates
to about 550 s (nine minutes) at the default limit. Above the limit
`:auto` runs hand-back without the projection (HyperCloudCore's plain-pair tolerance, HyperCloudCore >= 0.12.6) and
warns with the measured defect and the drift seen in a few jittered test cases (0.5e-4…2e-3 × defect per unit time; it
depends on the flow and is not a bound); on a lattice the defect is round-off and the line says so. `:strict` projects
whenever it closes walls, without a limit.

The summary line, for example:

```
Wall conservation (:auto): hand-back on tags [1, 2, 3, 4], plain weights projected (1024 rows, geometry preparation 0.003 s), expected mass drift: round-off (set: :Grid_volumes => :mls, …)
```

The time is that of the scheme's geometry preparation (the projection and the wall rows; it can include first-use
compilation). After a fallback the line promises round-off only when every active diffuse wall closes its
pairs (a mirror-only wall, also one you set with `:mirror_only`, rules it out), the plain weights are projected and the
geometry is static; with open faces it says that the total mass also follows the flux through them.

**Mass statistic.** With the switch (`:auto` or `:strict`) the run stores `:bgk_mass` (`Σ V ρ` over the stored particles
with the stored volumes, summed in at least Float64; a mixture's `Σ m_s n_s`) and `:bgk_mass_drift` (relative to the
first snapshot) per snapshot, and logs the relative drift over the run with the simulated and elapsed time. In a closed
domain (every active tag a wall) a drift above 1e-3 over the run is a warning; with open faces the line says that the
total mass follows their flux. If a name is taken (registered in PDEStudioCore's statistics registry, e.g. by a preset,
or stored already) the next free one (`:bgk_mass_2`, …) is used and the log says so. Nothing is stored when the volumes
are not among the snapshot fields, the ghosts are kept or the kinetic states are saved (`:save_relax`). Without the
switch no statistic and no line is added (a later release may add them to every BGK run). A dataset loaded from the
cache keeps the statistics it was computed with until it is recomputed.

## Lagged open flow

Set `:Boundary_open_flow` for a static, 2-D single-gas BGK run with `:PDE_block_width > 0`. Use integer grid tags and
assign both tags `FixedDirichlet()` in `:Grid_bc`. The initial condition supplies their values until the first update.
For a channel of length `L` starting at `x = 0`, a typical setting is

```julia
:Boundary_open_flow => Dict{Symbol, Any}(
    :interval => 0.5,
    :yspan => (0.0, H),
    :temperature => θ,
    :inlet => Dict{Symbol, Any}(:tag => 1, :x => 2h, :velocity => 0.3),
    :outlet => Dict{Symbol, Any}(:tag => 2, :x => L - 2h, :density => 1.0),
    :sections => (0.05, L - 0.05),
    :probes => ((0.05, H / 2), (L - 0.05, H / 2)),
)
```

The inlet uses the density fitted on its donor line. A scalar inlet velocity is the peak of the parabolic
streamwise profile over `yspan`, zero outside the span. A pair `(ux, uy)` gives a uniform velocity. The outlet
uses the prescribed density (pressure `density * temperature`) and fits the interior momentum and density
separately before dividing. Both ends clamp donor coordinates to the transverse span. Only the tagged ghosts
receive the fitted discrete Maxwellians. The velocity grid must resolve a decaying fit for each prescribed state.
Each update takes effect for the following interval. The integrator
ends a step at every update time and at the final time, including a partial last interval. A checkpoint preserves
the global time, the updated ghost states and the completed updates, from which the next update is found.
The stencil indices and weights are rebuilt from the restored particle cloud.
If a snapshot falls on an update, `:patch_loads` uses that snapshot's updated ghosts.

Optional `sections` lists the streamwise locations of vertical flux sections. The section quadrature is the
trapezoid rule over the full span height `H`: `section_samples` uniformly spaced interior samples (default 81) with
weight `dy = H / (section_samples + 1)` each, plus both span endpoints with weight `dy / 2`. The weights sum to `H`.
For exact samples of a Poiseuille profile at constant density the quadrature gives a mean velocity low by
`1 / (section_samples + 1)^2` relative; the section values still carry the error of the local fit to the donor field,
which near a wall on a coarse cloud can be larger. The density and velocity extrema and the peak momentum use the
interior samples only. `probes` lists points at which to fit the interior pressure.
Pressure probes, section samples and donor lines use a local fit to interior particles within the support radius.
This allows extrapolation at a surface or outside the cloud where an interior stencil has support.
Setup fails at points without support. For a static `PolylineShape` set `force_tag` to integrate kinetic traction over that patch
and optionally set `reference_pressure` to subtract a uniform pressure from the traction. The force estimate
requires a ghost-state boundary. The fit blends aligned ghosts of the selected tag and nearby interior donors.
Every tagged facet midpoint must have support from at least one of these sources.
For steady stopping add `:stop => Dict(:rtol => 2e-4, :mean_velocity => 0.2, :velocity_rtol => 1e-2)` with a force tag,
two pressure probes and a reference upstream section. After two or more updates, the change in streamwise
force and in the pressure difference between the first two probes must each be below `rtol` relative to the
current value. The first section's mean velocity must be within `velocity_rtol` relative to `mean_velocity`.
Both updates must have valid diagnostics.

`sim.metadata[:open_flow][:history]` records each update time and pre-update diagnostics. Each section
gives positive-x mass flux, integrated density, mass-weighted mean streamwise velocity, density and velocity
extrema, and peak momentum divided by centre density. Pressure probes and the two force components follow
the requested order and grid axes, respectively. The history flag `valid` marks finite diagnostics with positive
section densities and probe pressures. A non-positive or non-finite fitted density at a span endpoint makes that
section's mass flux, integrated density and mean velocity NaN, so the diagnostics are invalid. An invalid pressure
donor or section centre density produces a NaN in the corresponding fitted pressure or peak ratio. `transfer_bytes` counts the logical payload of metrics,
validation flags and, for multiple device parts, the compact donor exchange. Normal snapshots, checkpoint traffic and the
solver's own exchanges are outside this count. The metadata also gives the donor and ghost counts and whether
the steady condition was reached.

This option needs HyperCloudCore 0.12.4 or later. It supports the existing velocity-block device split
(`:PDE_devices`). Use a static cloud without particle adaptivity. The auxiliary buffers require running
without `set_memory_limit!`.

## `PDE_` — equation

| Key | Used by | Meaning |
|:----|:--------|:--------|
| `:name` | all | `:linear`, `:burgers`, `:euler`, `:bgk` or `:bgk_mixture` (keys of the last two: [`build_equation`](@ref)). Required. |
| `:blocks_per_launch` | `:bgk`, `:bgk_mixture` | Block form only. The number of blocks a launch of the scheme's pre-pass and flux pass covers. Use `:auto` (the default, resolved by HyperCloudCore), `0` (all available blocks at once) or a positive integer. The launch uses one copy of the scratch per block. See [BGK launch width](PDEs/bgk.md#Launch-width). |
| `:devices` | `:bgk`, `:bgk_mixture` | Block form only. Splits blocks over the devices of one node with a positive integer `n` for device ids `0:n−1` or a vector of device ids. On GPU storage register its device selector with [`set_device_selector!`](@ref). `Array` storage uses host parts. Fully diffuse walls at prescribed temperatures exchange compact per-ghost sums for bits-type precisions. Gas-temperature walls keep the wall-point row exchange. Split runs support moving boundary pieces and free bodies with HyperCloudCore 0.11.2 or later. Pairwise conservative diffuse walls are supported with full accommodation and prescribed static faces. Particle adaptivity, memory limits and active MOOD diagnostics require a single stepper. |
| `:block_width` | `:bgk`, `:bgk_mixture` | Runs the block form (HyperCloudCore's block pipeline) with `W` components per block; `0` (the default) is the standard form, other equations refuse a width. The width enters the parameter hash like every key, so a block run is stored apart from the standard run of the same configuration. See [BGK](PDEs/bgk.md). |
| `:D` | `:burgers`, `:euler`, `:bgk`, `:bgk_mixture` | Spatial dimension. Linear advection infers `D` from `:velocities`. |
| `:velocities` | `:linear` | One entry per dimension describing ``A_d``; see [Linear Advection](PDEs/advection.md). |
| `:gamma` | `:euler`, `:bgk` | Ratio of specific heats (BGK default `(D + 2) / D`; it fixes the internal degrees of freedom, see [BGK](PDEs/bgk.md)). |
| `:Nv` | `:bgk` | Velocity nodes per direction (`Nv^D` discrete velocities). |
| `:vmax` | `:bgk` | Half-width of the velocity grid (outermost node for Gauss–Hermite). |
| `:velocity_grid` | `:bgk` | `:uniform` (default) or `:gauss_hermite`. |
| `:vcenter` | `:bgk` | Centre of the velocity grid per direction (default `0`). |
| `:tau` | `:bgk` | Constant relaxation time; `Inf` is collisionless. |
| `:viscosity`, `:omega` | `:bgk` | Instead of `:tau`: `τ = μ / p` with `μ = viscosity * θ^omega` (`omega` default `0.5`). |

Every equation is in conservative form. `:PDE_representation` is still accepted so that the parameters of stored runs
keep their hashes: `:conservative` is ignored, any other value raises an `ArgumentError`.

## `Grid_` — domain and particles

| Key | Default | Meaning |
|:----|:--------|:--------|
| `:domain` | — | `:rectangular`, `:spherical`, `:shape`, or a pre-built `GeometricDomain`. Required. |
| `:shape` | — | With `:domain => :shape`: an `AbstractShape` of HyperCloudCore (boxes, balls, half spaces, their combinations, `Moving` pieces; see [Geometric Domains](@extref HyperCloudCore Geometric-Domains) and [Walls and Moving Boundaries](@ref)), or a string of Julia code building one, in which `T` is the run's float type (`"Ball((T(0), T(0)), T(1))"`). Prefer the string for `Moving` pieces: the parameter hash reduces the motion of a shape instance to `"Closure"`, so runs that differ only in the motion would share a cache file. |
| `:surfaces` | none | Surface mesh files for `surface_mesh(name)` in `:shape`: `Dict("bracket" => SurfaceFile("geometry/bracket.msh"))`. A [`SurfaceFile`](@ref) is identified by the content of the file, not by its path (a plain path string is refused); see [Geometry from CAD Files](@ref). |
| `:mins`, `:maxs` | — | Bounding box (tuples of length `D`). A spherical domain uses their midpoint as center and half the first extent as radius; a shape needs them where it is unbounded (a piston's half space, a periodic axis). |
| `:periodic` | `false` | `Bool` or `NTuple{D, Bool}`. |
| `:bc` | none | Boundary conditions: `Dict(tag => bc)` where `bc` is an `AbstractBoundaryCondition` (e.g. `slip_wall()`, `diffuse_wall(θ)`, see [Walls and Moving Boundaries](@ref)), `:outflow`, `:fixed_dirichlet`, or the name of a zero-argument constructor (looked up in HyperCloudCore, then in `Main`; see [`parse_bc`](@extref HyperCloudCore HyperCloudCore.parse_bc)). A string is parsed as Julia code. With surface meshes, a `Dict` with `String` keys may name the tags: `"bracket"` (every patch of the surface), `"bracket/inlet"` (a patch by name), `"bracket/3"` (by number) and `"7"` (the tag 7); see [Boundary conditions by name](@ref). |
| `:Ns` | — | Particles per direction (tuple). The nominal spacing is `(maxs - mins) ./ Ns`. |
| `:randomness_factor` | — | Jitter per direction as a fraction of the spacing (tuple). |
| `:seed` | `42` | RNG seed for the jitter. |
| `:geometry_check` | `:warn` for mesh trees, `:off` otherwise | Inspect the snapped host cloud before device transfer. `:warn` logs a summary, `:strict` stops setup with the geometry report on warnings, and `:off` skips the preflight. Unresolved probes warn and stop strict setup. |
| `:geometry_options` | `GeometryOptions()` | Override the geometry screen thresholds and diagnostic mirror fit degree. Use [`GeometryOptions`](@extref HyperCloudCore HyperCloudCore.GeometryOptions). |
| `:mover` | `:none` | Grid motion: `:none`, `:lagrangian`, `:scaled_lagrangian` (factor `:mover_alpha`) or `:sinusoidal` (amplitude `:mover_amplitude`); see [Moving Grids](@extref HyperCloudCore Moving-Grids-(ALE)). Lagrangian movers need `fluid_velocity` for the equation; all built-in equations define it. With the MUSCL scheme they run in HyperCloudCore's conservative `LagrangianFrame` (the frozen-velocity form gained mass at shocks at a rate independent of the resolution). |
| `:volumes` | `:shepard` | Particle volume estimator: `:shepard` (`:volumes_sweeps`) or `:mls` (`:volumes_degree`, `:volumes_samples_per_dx`); see [Particle Volumes](@extref HyperCloudCore Particle-Volumes-and-Adaptivity). Used for the initial volumes and, on a moving grid, for the re-estimation after every step and every adaptation call. On a moving grid Shepard volumes give a resolution-independent bias in the discrete mass; `:mls` converges but costs about 3 (1-D) to 20 (2-D) time steps per re-estimation. |

The geometry report uses registered surface and patch names with numeric or named
boundary conditions. It marks shared tags with ambiguous ownership. Builders save
the report in `context[:GeometryReport]`. The preflight uses HyperCloudCore
0.12.3 or later and runs by default for mesh grids. Set
`:Grid_geometry_check => :off` to skip the added setup time.
Existing run hashes are unchanged when both geometry keys are absent.

!!! note "`:Grid_bc` and `:Grid_bc_map`"
    Boundary conditions are read from `:Grid_bc`; `:Grid_bc_map` is accepted as an alias when `:Grid_bc`
    is absent (HyperCloudCore's `build_domain`). Other spellings are silently ignored.

!!! note "Objects in the parameters (PDEStudioCore 0.9)"
    The parameters name the cache file of a run, so PDEStudioCore 0.9 stores and hashes an object in them
    (a boundary condition, a shape, a pre-built `GeometricDomain`) by what its `param_identity` declares, and
    refuses objects of types that declare nothing, and functions. HyperCloud declares it for the boundary
    conditions (`FixedDirichlet`, `OutflowBC`, `ExtrapolationBC`, `MirrorBC` with `SlipWall`/`DiffuseWall`), the
    shapes (boxes, balls, half spaces, their combinations, `Translated`, `Rotated`, `Tagged`, `Moving`, and with
    HyperCloudCore 0.12 `Cylinder`, `Extruded`, `PolylineShape` and `TriangleSurface`) and
    `GeometricDomain` (its label, bounds, periodicity, boundary conditions and shape; not its `is_interior`,
    `get_tag` or derived fields, so a domain built from functions needs a label of its own per region). A
    `Cylinder` is identified by its stored fields (first endpoint, unit axis, length, radius, `open`), an
    `Extruded` shape by the 2-D shape, axis, `lo`, `hi` and cap tags. A mesh (`PolylineShape`,
    `TriangleSurface`) is identified by its precision, its vertex and element counts and a SHA-256 digest of its
    content: the vertices, segments or triangles, tags, CAD normals and curvatures (when given), crease angle and
    `smooth_normals`, as the constructor stores them (so a matrix and a vector of points give the same identity),
    encoded as little-endian bytes in a fixed order with lengths. Supplied CAD normals are stored as unit
    vectors, so a normal given with another length is the same input. A 3-D CAD seam can mark missing normals
    with NaN placeholders. The digest is the same in every session; any change of
    these inputs (also the order of the elements, or `-0.0` for `0.0`) changes it, while the fields the
    constructor derives (facet and corner normals, adjacency, search tree, moments) are not part of it. The
    identity determines the geometry for a crease angle given as a `Float64` (the supported way; vertices and CAD
    data are converted to the precision before anything is derived from them): the crease angle is stored and
    hashed as a `Float64`, while HyperCloudCore derives the sharp edges from the angle as given, so an angle given
    with more precision than `Float64` (a `BigFloat`) is narrowed before hashing and can give a different
    geometry at the same identity. Supported precisions are `Float32` and
    `Float64` (other precisions are not supported), and the configuration hash needs a 64-bit Julia. A
    `Moving` piece whose motion is a function, or a `Tagged` piece with a tag function, can't be compared: give
    such a shape as a string in `:Grid_shape`. A boundary condition or wall operator of your own declares its
    identity with `PDEStudioCore.@param_struct MyBC` when its fields are data (or `param_identity`).

## `Weight_` — MLS weight function

| Key | Meaning |
|:----|:--------|
| `:name` | `:exponential` or `:inverse`. Required. |
| `:range` | Support radius in multiples of the largest grid spacing. Required. High reconstruction orders need a larger range (the examples use `5.5`). |
| `:alpha` | Shape parameter of the weight. Required. |

## `IC_` — initial condition

`:name` selects the initial condition; every other key is converted to the simulation type `T`.

| `:name` | Type | Keys |
|:--------|:-----|:-----|
| `:gauss` | [`Gauss`](@ref) | `:a` (amplitude, length `M`), `:b` (center, length `D`), `:width` |
| `:box` | [`Box`](@ref) | `:u_bg`, `:u_box` (length `M`), `:mins`, `:maxs` (length `D`) |
| `:sine` | [`Sine`](@ref) | `:a`, `:c_offset` (length `M`), `:period` (length `D`) |
| `:riemann` | [`Riemann`](@ref) | `:uL`, `:uR` (length `M`), `:p0` (length `D`), `:n` (optional, default `+x`, normalized) |
| `:s_riemann` | [`SRiemann`](@ref) | as `:riemann`, plus `:width` |
| `:q_riemann` | [`QRiemann`](@ref) | `:states` (tuple of `2^D` states, binary ordering), `:p0` |

States are given in the variables the equation evolves. For Euler these are the conservative
variables ``(\rho, \rho\vec u, E)``.

## `Scheme_` — spatial discretization

| Key | Default | Meaning |
|:----|:--------|:--------|
| `:name` | — | `:MUSCL`, `:Upwind`, `:Central` or `:WENO`. Required. |
| `:order` | — | Consistency order (expected convergence rate; MUSCL reconstructs with degree `order - 1`). `:Upwind` only supports `1`, `:WENO` needs at least `2`. |
| `:MLS_order` | `0` | Fixed order of the MLS divergence operator; `0` follows each particle's current order. |
| `:moment_correction` | `false` | `:MUSCL` with `:order => 1` only: adds a non-negative dissipation that cancels the first moment of the Rusanov dissipation, so the first-order scheme is consistent on irregular clouds (no wave lag). Ignored for higher orders. See HyperCloudCore's [moment-corrected first-order dissipation](@extref HyperCloudCore Moment-corrected-first-order-dissipation). |
| `:streamed` | `false`; `true` for the block form | `:MUSCL` only: the divergence is accumulated in the flux pass with cached per-slot weights instead of buffering the flux differences per neighbour slot and fitting them afterwards: the same scheme up to round-off, no per-slot buffer. The default of the block form of the BGK models (`:PDE_block_width`), where the buffer dominated the memory and the streamed pass is faster on GPUs; `false` gives the buffered divergence there. See HyperCloudCore's [streamed divergence](@extref HyperCloudCore Streamed-divergence). |
| `:conservative_plain_weights` | `false` | `:MUSCL` order `1` or `2` with streamed divergence on a static cloud. Projects the cached linear divergence weights so reciprocal interior pairs exchange equal and opposite fluxes. Requires `:Adapt_enabled => false` and, for order `1`, `:Scheme_moment_correction => false`. Brings the mass drift to round-off; leaves the speed of a moving diffusive wall unchanged. See [Shared wall density and conservative interior weights](@ref) and [Known limit: moving diffusive walls on jittered clouds](@ref). |
| `:upwind_alg_nd` | — | `:Upwind` only: `:Classic` (any system), `:Tiwari` (scalar) or `:Praveen` (scalar, 2D). |

The schemes are described in HyperCloudCore: [MUSCL](@extref HyperCloudCore MUSCL-Reconstruction-and-Limiting),
[Upwind](@extref HyperCloudCore Upwind-Divergence), [Central](@extref HyperCloudCore Central-Divergence) and
[WENO](@extref HyperCloudCore Meshfree-WENO) (scalar equations only).

## `Flux_`, `Limiter_`, `MOOD_`

| Key | Default | Meaning |
|:----|:--------|:--------|
| `:Flux_name` | — | `:Rusanov`, `:AlignedRusanov` (the dissipation oriented by the signs of the divergence weights, see HyperCloudCore's [MUSCL](@extref HyperCloudCore MUSCL-Reconstruction-and-Limiting)) or `:Upwind`. Required. |
| `:Flux_shared_wall_tags` | `()` | Experimental tuple of distinct conservative diffuse face tags, e.g. `(3, 4)`. Uses one emission density per particle, face and species on the selected faces. Requires MUSCL on a fixed 2-D or 3-D box. Fixes the speed of a moving diffusive wall on jittered clouds; alone it makes the mass drift worse. See [Shared wall density and conservative interior weights](@ref) and [Known limit: moving diffusive walls on jittered clouds](@ref). |
| `:Limiter_name` | `:none` | `:none`, `:minmod`, `:superbee`, `:VK` (Venkatakrishnan), `:BJ` (Barth–Jespersen). |
| `:Limiter_mode` | — | Required by every active limiter, e.g. `:hard`. |
| `:MOOD_criterion` | `:none` | `:none`, `:only`, `:PAD` (admissibility only), `:U1`, `:U2`, `:U3` (the maximum principle up to the non-advective terms of the equation: keeps smooth Euler flow such as vortices and shear layers at full order), `:K` (for the kinetic models, see [MOOD for a kinetic model](@ref)). For comparisons, the criteria of other a posteriori limiters (HyperCloudCore's "MOOD criteria from the literature"): `:NAD` (the range-relaxed maximum principle), `:SMIN` (the minimum principle of the specific entropy) and `:SPROD` (the entropy-production indicator of eMOOD); the entropy criteria need an equation with an entropy (Euler, BGK in the standard form). |
| `:MOOD_strategy` | `:none` | `:EPD0`, `:SEPD0`, `:EPD1`, `:EPD2`. Required when a criterion is set. |
| `:MOOD_delta_relax` | — | Required by `:U1`/`:U2`/`:U3`/`:K`. Multiplied by the cell volume `prod(dx)`. |
| `:MOOD_diagnostics` | `false` | `true`: the stepper records what MOOD rejects and why (HyperCloudCore's `MOODDiagnostics`), and every snapshot stores the record of the steps since the previous one as per-particle fields (`mood_rejections`, `mood_reasons`, `mood_component`, `mood_violation`, `mood_range`, `mood_transport`, `mood_drops`, `mood_lowered_steps`, …: [`MOOD_DIAGNOSTIC_FIELDS`](@ref HyperCloud.MOOD_DIAGNOSTIC_FIELDS)), with the rejections per component in the run's metadata. The run itself is unchanged; it is another dataset (the key is a parameter). A method without MOOD (`:MOOD_criterion => :none`) records nothing and stores none of the fields. Split runs support this flag only with MOOD disabled. |
| `:MOOD_plateau` | `1e-3` | `:U2` only: a component that varies across the stencil by less than this fraction of its global range is not checked. Keeps smooth far fields (e.g. a vortex tail) at full order; `0` turns it off. |
| `:MOOD_curvature_ratio` | `0.5` | `:U2`, `:U3` and `:K`: Diot's curvature-magnitude test, applied among the nearest neighbours; `0` turns it off. |
| `:MOOD_tolerance`, `:MOOD_gate` | `0.3`, `8` | `:U3` only: the cap of the tolerance at rough stencils (times `N^(-3/(2D))` and the scale of the state) and the factor on `Δt` times the non-advective rate. `0` for either: no tolerance. |
| `:MOOD_smooth`, `:MOOD_jump`, `:MOOD_noise` | `0.05`, `0.1`, `1e-3` | `:U3`: when a component counts as rough (second differences against its range over the stencil and against its scale) and when a stencil counts as next to a jump (no tolerance). `:MOOD_smooth` is read by `:K` as well. |
| `:MOOD_relative`, `:MOOD_relax`, `:MOOD_flat` | `0.02`, `1`, `1e-5` | `:K` only: the tolerance of a smooth component, as a share of its range over the stencil, as a multiple of the implicit (collision) increment of the candidate, and the level relative to the particle's whole distribution below which a component counts as constant. `0` for all three: the strict principle. |
| `:MOOD_delta0`, `:MOOD_epsilon` | `1e-4`, `1e-3` | `:NAD` only: a variable may leave the range of its stencil by `max(delta0, epsilon · range)`; `delta0` is absolute, in the units of the state. No `:MOOD_delta_relax`. Published values: Dumbser et al. 2014 `0`, `1e-3`; Tavelli–Dumbser `2e-3`, `1e-3`; Macca–Boscarino `1e-3`, `1e-2` (also `1e-2`, `1e-1` and `1e-4`, `1e-3`); eMOOD's reference detector `1e-4`, `1e-3`. |
| `:MOOD_epsilon2` | `:MOOD_epsilon` | `:NAD` only: the share for a particle that has already dropped an order in the step (the second pass of eMOOD's reference detector: `0.1`). |
| `:MOOD_primitive` | `false` | `:NAD` only: `true` tests the primitive variables (`ρ, u, p` for the Euler equations) instead of the conserved ones. Standard form only. |
| `:MOOD_entropy_tolerance` | `0` | `:SMIN` only: how far the specific entropy `log(p / ρ^γ)` of a candidate may fall below that of its stencil. |
| `:MOOD_beta` | — | Required by `:SPROD`, the entropy-production indicator of eMOOD: a candidate is rejected if the entropy per volume `S = −ρ log(p / ((γ − 1) ρ^γ))` of its particle changed by more than `beta` (after the scaling below). The paper gives no value: it is chosen per test case, on the coarsest resolution. |
| `:MOOD_beta2_factor` | `5` | `:SPROD` only: the threshold is `beta2_factor · beta` for a particle that has already dropped an order in the step (the paper's `β₂ = 5 β₁`). |
| `:MOOD_entropy_scaling` | `:times_h` | `:SPROD` only: `:times_h` compares `ΔS · h̄` (what the paper uses under mesh refinement; `h̄` the particle spacing), `:none` `ΔS`, `:over_h` `ΔS / h̄` (the paper's eq. 12). |
| `:MOOD_components` | — | Restricts the verdict of the criterion (`:U1`, `:U2`, `:U3`, `:K`, `:NAD`) to these variables, e.g. `1` (GP-MOOD: the density) or `(1, 3)` with `:MOOD_primitive` in 1-D (eMOOD's reference detector: density and pressure). HyperCloudCore's `OnComponents`; standard form only. |
| `:MOOD_before_implicit` | `false` | `true`: the criterion (any of them) is applied to the transport part of the candidate, i.e. without the implicit (collision) terms of its stage (HyperCloudCore's `BeforeImplicit`; the check of Willems et al., arXiv:2512.11598, with `:U1` / `:U2`). No effect without implicit sources. |
| `:MOOD_shock_only` | `false` | `true`: the criterion is asked only where `div u < −sigma_v` or `Σ_d |∂_d p| / p > sigma_p`, everywhere else the candidate is accepted (HyperCloudCore's `ShockOnly`: the compressibility–shock detection of GP-MOOD, arXiv:2110.08683). `:MOOD_sigma_v` and `:MOOD_sigma_p` default to the paper's `5`; both are dimensional (a rate, an inverse length). GP-MOOD's criterion behind it: `:U2` with `:MOOD_plateau => 0` and `:MOOD_components => 1`, strategy `:EPD1`. Euler, and BGK in the standard form. |
| `:MOOD_relative_wall` | `0` | `:K` only: the share of its range a **rough** component may leave it by next to a boundary (a boundary particle in the stencil). At a kinetic wall the components are rough by construction (the emitted values jump against the gas, the mirrored ones kink), and without a share the particles along a diffuse wall drop in nearly every stage; `0.02`, the value of `:MOOD_relative`, is the natural share. Set it only together with conservative walls (`diffuse_wall(…; conservative = true)`) and with `:EPD1`: on the ghost states alone the share lets the wall create mass (see [MOOD for a kinetic model](@ref)). |
| `:MOOD_rough` | `4` | `:K` only: a component is rough (no tolerance) where its second differences exceed `:MOOD_smooth` times its range and this factor times `(h/ℓ)^(3/2)` of the scale of the distribution (`h` the spacing, `ℓ` the largest extent of the domain). Larger: marginally resolved layers keep full order (`EPD2` on a shear layer: 16), kinks such as the head of a rarefaction lose their bound. |

See HyperCloudCore's [Numerical Flux Functions](@extref HyperCloudCore Numerical-Flux-Functions), the
[limiters](@extref HyperCloudCore Slope-limiting-(*a-priori*)) and
[MOOD](@extref HyperCloudCore Multi-Dimensional-Optimal-Order-Detection-(MOOD)) for what the options do.

## `Time_` — time stepping

| Key | Meaning |
|:----|:--------|
| `:stepper` | Explicit: `:Euler`, `:RK2` (SSP), `:RK2Ralston`, `:RK3` (SSP), `:RK4SSP` (SSPRK(5,4), Spiteri–Ruuth), `:RK4` (classical). IMEX: `:IMEXEuler`, `:ARS222`, `:ARS233`, `:PRSSP3`, `:SSP332`. |
| `:CFL` | CFL number; the step is recomputed every iteration. It is not a classical Courant number, see [what the CFL number means on a point cloud](@extref HyperCloudCore What-the-CFL-number-means-on-a-point-cloud). Kinetic (BGK) runs: 2.5 in 2-D, 4 in 3-D, 1 in 1-D, and a warning above the measured limit ([Time step of kinetic runs](@ref)). |
| `:dt` | Fixed time step, used when `:CFL` is absent. |
| `:tmax` | Optional override of the global `:tmax`. |
| `:full_search_per_stage` | `true` rebuilds the neighbour lists at every stage of a moving grid (default `false`). |
| `:mood_substeps` | `true` (default): with an explicit SSP tableau MOOD checks the forward Euler substeps `Y + (Δt/C) K` of the canonical Shu–Osher form instead of the stage values, so the admissibility of every substep carries over to every stage and the result (also for `:RK4SSP`, whose final update reuses earlier substeps). `false` checks the stage values. |

IMEX steppers treat the source terms implicitly and are used with the kinetic pipeline. See
HyperCloudCore's [Butcher Tableaus](@extref HyperCloudCore Butcher-Tableaus) for the properties of each
tableau.

## `Adapt_` — particle insertion and merging

Optional; mainly for Lagrangian grids. See
[Particle insertion and merging](@extref HyperCloudCore Particle-insertion-and-merging).

| Key | Default | Meaning |
|:----|:--------|:--------|
| `:enabled` | `false` | Insert and merge particles between time steps. |
| `:max_gap`, `:min_gap` | by the dimension, `0.5` | Pair distances (in units of the spacing) above which a particle is inserted and below which a pair is merged. `:max_gap` is `1.6` in 1-D and 2-D and `1.6 √(D/2)` above (1.96 in 3-D): the longest diagonal of a lattice cell must not count as a gap. |
| `:clearance` | by the dimension | Free radius required around an insertion point: `0.7` in 1-D and 2-D, `0.7 √(D/2)` above (0.86 in 3-D). |
| `:samples_per_dx` | `2` | Lattice resolution of the conservative remap. |
| `:exclude_reduced_order` | `true` | No events near particles whose MOOD order was lowered. |
| `:max_events` | unlimited | At most this many insertions/merges per round. |
| `:max_rounds` | `8` | A call repeats detection, remaps and neighbour search until no pair violates the rules, at most this many times (`1`: one round per step). |

Every adaptation call is exactly conservative with respect to `Σ V_i U_i`, also with several events per call
and, on a moving grid, across the volume re-estimation that follows (see
[Particle insertion and merging](@extref HyperCloudCore Particle-insertion-and-merging)).

On a moving cloud with open boundaries the same call keeps the cloud inside the region:
an interior particle that has left the region is removed with its content (the outflow), unless it crossed a wall
(`MirrorBC`), where it is put back onto the wall, and the gaps between the cloud and a boundary it receded from
(an inflow) are refilled with seeds between the first interior particles and the ghosts. What leaves and what the
seeds bring is not part of the conserved balance of the call.

The number of particles at the end is stored in the statistic `final_particle_count`.

## `Kinetic_` — relaxation system

`:Kinetic_velocities` makes a run (of a non-BGK equation, not named `:run_direct_simulation`) the kinetic relaxation, see [`run_simulation`](@ref); `:save_relax` is also read by BGK runs.

| Key | Default | Meaning |
|:----|:--------|:--------|
| `:velocities` | — | Kinetic speeds, one `NK`-tuple per dimension, reproducing the conserved state and flux with the chosen `:interior_factor`. Use [`generate_relax_params`](@ref). |
| `:indices` | — | Edges (a `Vector{Int}` or a tuple) mapping kinetic to macroscopic variables (see [`Kin2Macro`](@ref)). |
| `:epsilon` | — | Relaxation time ``\epsilon \ge 0`` (checked in the precision `:T`): `0` is the stiff limit (relaxation to the equilibrium in each implicit stage; needs an IMEX tableau), `Inf` the collisionless limit (no relaxation). A negative value, NaN, or a positive value that underflows to zero in `:T` raises an `ArgumentError`. |
| `:interior_factor` | `D` | Scaling of the inverse kinetic speeds in the Maxwellian. |

## Complete example

```julia
using HyperCloud, StaticArrays

vels, idx = generate_relax_params(2.0, 1, 1)

params = Dict{Symbol, Any}(
    :sim_func_name => :run_simulation,             # the Kinetic namespace below makes it the kinetic relaxation
    :tmax => 0.5, :snapshots => 10,

    :PDE_name => :burgers, :PDE_D => 1,

    :Grid_domain => :rectangular, :Grid_mins => (-1.0,), :Grid_maxs => (1.0,),
    :Grid_periodic => true, :Grid_Ns => (200,),
    :Grid_randomness_factor => (0.2,), :Grid_seed => 10,

    :Weight_name => :exponential, :Weight_alpha => 1.0, :Weight_range => 5.5,

    :IC_name => :gauss, :IC_a => (1.0,), :IC_b => (0.0,), :IC_width => 0.5,

    :Scheme_name => :MUSCL, :Scheme_order => 2,
    :Flux_name => :Rusanov, :Limiter_name => :none,
    :MOOD_criterion => :U2, :MOOD_strategy => :EPD1, :MOOD_delta_relax => 1e-4,

    :Time_stepper => :ARS222, :Time_CFL => 0.2,

    :Kinetic_velocities => vels, :Kinetic_indices => idx, :Kinetic_epsilon => 1e-6,
)

sim = run_simulation(params)           # `nothing` if anything failed (the error is logged)
exact = analytical_solution(params)
exact(SVector(0.3, 0.5))               # exact state at x = 0.3, t = 0.5
```
