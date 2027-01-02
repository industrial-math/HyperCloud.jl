# Changelog

All notable changes to HyperCloud.jl are documented here. The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and the package uses [semantic versioning](https://semver.org/); before 1.0, a minor release may break. Numbers in parentheses are pull requests on GitHub (`industrial-math/HyperCloud.jl`); releases before the move to GitHub (early November 2026) were developed on a private Forgejo server and carry no numbers. HyperCloud builds on [HyperCloudCore.jl](https://github.com/industrial-math/HyperCloudCore.jl); each release says which HyperCloudCore version it requires.

## [Unreleased]

### Added

- Examples `bgk_2d_cavity` and `bgk_2d_reservoir_channel` (T213 W4): the recommended `:Wall_conservation => :auto`
  set-ups on lattice clouds. `bgk_2d_cavity`: a closed lid-driven square (BGK, γ 2, Nv 8², τ 0.05 so Kn ≈ 0.05, a
  static lid with the prescribed velocity 0.1, Mach ≈ 0.07, ARS222, 20², t = 1); hand-back on all four walls, relative
  mass drift -5e-14 (40 s on one thread of a loaded machine). `bgk_2d_reservoir_channel`: collisionless flow through a
  channel (a = 0.4, a/h = 5, 376 particles) between two chambers whose far faces are `FixedDirichlet()` at densities
  about 0.54 and 0.46, from a smooth ramp (a jump at an open-face/wall corner stops hand-back with "emission factor
  would clip"); hand-back on the walls next to the open faces, RK2, t = 4 (21 s on one thread). Its net open-face
  flux (dM/dt from `:bgk_mass`, exactly in − out since the walls balance) relative to the inlet flux is 1.6e-4 at t = 4
  and 1.3e-5 at t = 10. Both write the scheme hand-back needs out, so they also run with `:Wall_conservation => :off`.
  The `examples` test group checks hand-back in the summary line, no clipping error, the cavity drift (< 1e-12, at 16²
  and t = 0.5) and the channel balance (< 5e-4).
- **`:Wall_conservation`** (`:off`, the value without the key; `:auto`; `:strict`): one run key for a closed-vessel mass
  balance at diffuse walls (T213 §4, candidate C4). The switch applies to the eligible walls: the diffuse walls left at
  the default closure (`diffuse_wall(Tw)`, also `conservative = false` written out); walls with an explicit closure keep
  it. With `:auto` the eligible walls get mirror hand-back when the run is in its scope (single-gas static BGK,
  fixed-temperature fully accommodating walls on the active tags, open faces `FixedDirichlet`/`OutflowBC`, MUSCL2
  streamed, Rusanov/AlignedRusanov, MLS volumes, MOOD off, one device, a static cloud), otherwise the pair closure where
  HyperCloudCore accepts it (not on a moving cloud; with shared emission, `:Flux_shared_wall_tags`, not for a `:gas`
  wall; on a state split over devices not for a `:gas` wall or a wall on a moving piece), otherwise mirror-only; one log line gives the closure per active tag and why hand-back was not used
  (a warning, in 1-D an info when no wall stays mirror-only: there is no tangential bias). `:strict`: for the eligible
  walls, hand-back with the plain-weight projection (no row limit), or an error naming the reason (no fallback); it
  refuses a user-set `:Scheme_conservative_plain_weights => false`. With no eligible wall on an active tag (every
  diffuse wall has an explicit closure, or the default walls have no boundary particle, e.g. a periodic axis) both
  modes log one info line and run the walls as given. An eligible wall without a boundary particle beside active ones
  stays as given too and decides nothing (no fallback closure, no projection, not in the summary line). The global exclusions are checked before the grid, the walls on the active tags after it (an unused `:gas` or
  partially accommodating tag does not exclude hand-back; MUSCL2 with `:Scheme_moment_correction` still resolves to
  hand-back, HyperCloudCore applies the correction at order 1 only). The switch sets `:Grid_volumes => :mls`,
  `:Scheme_name => :MUSCL`, `:Scheme_order => 2`, `:Scheme_streamed => true` and `:Flux_name => :Rusanov` where the
  user did not set them (in the run's copy: the stored parameters and hash are the given ones), and projects the plain
  weights up to `:Wall_conservation_max_rows` plain rows (default 2e5, in every dimension; counted exactly before the flux
  is built with HyperCloudCore's ring rule, one host pass without per-row allocations). Projection times measured on
  25 % jittered 3-D clouds (3 threads): 1.2 s at 9.3e3 rows, 36 s at 5.1e4, 311 s at 1.5e5; a least-squares fit of log
  time against log rows through these points has the exponent 2.0 and extrapolates to about 550 s at 2e5. Above the limit `:auto` runs hand-back with HyperCloudCore's
  plain-pair tolerance and measures the plain-pair defect (`handback_plain_defect`). Where plain pairs fail the
  round-off check (about 0.14 on the sampled 25 % jittered clouds) mass leaks through them, so the round-off claim
  does not hold: it warns with the measured defect and the drift range seen in a few jittered test cases (0.5e-4…2e-3 ×
  defect per unit time; it depends on the flow and is not a bound). Where they are reciprocal (lattices) the summary
  stays an info line with the measured defect. The summary reports the projection's rows and the time of the
  geometry preparation (it can include first-use compilation; also when the user set the key; omitted where it is not
  measured, e.g. on a split state) and, with open faces, that the wall balance is exact while the total mass follows
  the open-face flux. After a fallback it promises round-off only when every active diffuse wall closes its pairs
  (explicit `:mirror_only` walls included in the check), the plain weights are projected and the geometry is static.
  The pair-closure note quotes the +39 % wall drag of the earlier operator test at a wall at rest, separately from the
  sliding-lid shear. The geometry is prepared after the
  stepper's final buffer sizes, so the first step finds it prepared. Measured in the closed 2-D lid box (Nv 8², τ 0.05,
  t = 1, 16²): `:auto` equals the explicit hand-back set-up bit for bit, relative mass drift of order 1e-13 on the
  lattice and at 25 % jitter. The path without the projection needs HyperCloudCore >= 0.12.6 (`handback_plain_tolerance`,
  `handback_plain_defect`).
  **Without the key nothing changes**: no parameter, hash, log line, statistic or result (checked against 387d2b3 for
  mirror, pair, pair + MOOD, hand-back, mixture and checkpoint-resume runs).
- With `:Wall_conservation => :auto` or `:strict`, the run stores the statistics `:bgk_mass` (`Σ V ρ` per snapshot with
  the stored volumes, summed in at least Float64; a mixture's `Σ m_s n_s`) and `:bgk_mass_drift` (relative to the first
  snapshot; not stored for a zero or nonfinite initial mass, which warns), and logs the relative drift over the run at
  the end; a drift above 1e-3 over the run in a closed domain is a warning (T213 threshold (a)); with open faces the
  line says that the total mass follows their flux. If a name is registered (PDEStudioCore's statistics registry, e.g.
  a preset) or stored already, the next free name (`:bgk_mass_2`, …) is used and the log says so. A host reduction of the
  stored snapshots; skipped without stored volumes, with kept ghosts or with `:save_relax`. A later release may enable
  the statistic and the drift line for every BGK run. Datasets loaded from the cache keep the statistics they were
  computed with until they are recomputed.
- `diffuse_wall(Tw; conservative = :mirror_only)`: a mirror-only wall chosen explicitly, which `:Wall_conservation`
  keeps. Without the switch it is the wall of `conservative = false`; its stored form names `conservative=:mirror_only`
  (the default's form is unchanged). The error for an unknown `conservative` mode lists the new value.
- Runs warn, once per run, after the scheme and the stepper are set up (a run refused up to there gets no such
  warning; one refused later, e.g. for its snapshot fields, open-flow plan or checkpoint, can still have warned), and
  only for active wall tags (a periodic axis has none), about four wall set-ups that run without an error and give a wrong
  result or no wall mass balance. Each warning names the tags, the risk and the remedies that apply to the run, and
  points to "Which wall closure?" in the wall guide. No numerics, no stored parameter hash and no error condition
  changes.
  - **Pair closure in D ≥ 2** (`diffuse_wall(…; conservative = true)`, tags not in `:Flux_shared_wall_tags`, MUSCL
    with wall faces): the closure enforces the local wall mass balance subject to its assumptions but gives the wrong tangential wall momentum for gas
    flowing along the wall, at walls at rest too (an operator test fed with the exact free-molecular Couette state:
    about 39 % too much wall drag at a/h = 10, 20 and 40, linear in the drift speed over the tested range). It
    replaces the warning for sliding walls, which fired only for a moving wall; a sliding tag is now named inside the
    one message ("can mispredict its wall shear"). Only remedies the run's set-up does not already exclude are offered:
    `conservative = :mirror_handback` (single-gas BGK, static geometry, one device, walls with full accommodation and
    a fixed temperature; the message names the remaining prerequisites), `:Flux_shared_wall_tags` (a static Cuboid
    with its standard face tags, one device, no wall velocity field and no `:gas` closing face) and mirror-only walls.
  - **`:Scheme_conservative_plain_weights => true` with mirror-only diffuse walls only**: plain weights alone do not
    enforce the wall mass balance, and with mirror-only walls they can make the inflow/outflow imbalance worse
    (free-molecular channel between two reservoirs: imbalance 14.4 % → 6.4 % at length 1, 19.3 % → 42.0 % at length
    5). Hand-back is offered as a remedy only for a single gas. When neither plain weights nor a closing wall can
    warn, the cloud is not scanned.
  - **Pair closure with Shepard volumes** (`:Grid_volumes` omitted or `:shepard`): the wall mass budget uses the
    selected volumes, and a Shepard volume gives a wall particle a whole cell, so the balanced sum is not the physical
    mass.
  - **Closing and mirror-only diffuse walls together** (pair-closed or shared planar tags next to mirror-only tags):
    mass can leave or enter through the mirror-only walls.
    (Hand-back next to other tags is already refused.) Slip walls count as neither.
  - The closure-dependent warnings (pair closure, Shepard volumes, mixed tags) need the built scheme to carry wall
    faces: with Central, HyperCloudCore falls back to ordinary ghost walls and says so; WENO refuses BGK runs
    earlier, with an error.

### Changed

- `docs/src/walls.md` opens with a table "Which wall closure?" (single-gas vessel with static walls, closed or with
  open faces; mixtures, moving walls, split devices, MOOD and `:Boundary_open_flow`; prescribed tangential wall
  velocity; no balance needed) that separates the wall's mass balance from the total mass, lists per closure the
  conditions the runner enforces apart from the recommendations, says that `conservative = true` is not the
  recommended conservative choice for flow along walls (hand-back is, also for open-face channels with static walls)
  and that mirror-only walls can leak, and quotes the free-molecular annulus torque of the pair closure (−8.08 % and
  −14.72 % at 25 and 50 cells across the gap). "Known limitation: sliding walls" is renamed "Known limitation:
  tangential flow along pair-closed walls".
- `diffuse_wall(Tw; conservative = :mirror_handback)` walls can border open faces: the runner accepts active tags
  with `FixedDirichlet()` or `OutflowBC()` next to hand-back walls (it needs the HyperCloudCore change that lets the
  hand-back selection exclude them, hyperclouddev-T214) and skips the wall-support and velocity checks for them.
  Their ghost slots stay ordinary boundary fluxes, so the total transport mass rate equals the signed flux through
  the open ghost slots to round-off (a global balance; an individual wall has no separate zero-flux guarantee). Pairwise
  (`conservative = true`), mirror-only and gas-temperature walls and other conditions next to hand-back walls are
  still refused; the message now says which condition the tag has and which conditions are accepted.
  A tiny channel between two reservoirs (a/h = 5, Nv = 6, standard and block form, Dirichlet or outflow far face)
  passes the runner, and the same cloud closed with hand-back walls keeps its mass. Built through the runner's
  builders, each stage's mass rate equals the independently rebuilt inlet plus outlet ghost-slot flux, and the
  outflow ghosts hold their donors' stage states.
  The emission factor must stay in `[-1, cap]` (cap 4) and is never clipped; the error ("emission factor would
  clip") now gives the factor and the violated bound. A steep jump next to the walls can violate either bound: with
  a reservoir density of 1 against 0.5 at the inlet face (`:IC_uL => (1, 0, 0, 1)` in that channel) the factor
  was about −1.3 next to the inlet corners, below the lower bound, so raising the cap does not help. Start from a
  smooth state there. The "Which wall closure?" table, the list of conditions the runner enforces for hand-back and
  the hand-back remedy of the pair-closure and plain-weights warnings ("open faces with `FixedDirichlet()` or
  `OutflowBC()` are fine; no `:Boundary_open_flow`", where it said "a closed vessel: no open flow") say so.
- `docs/src/walls.md` and the `diffuse_wall` docstring state that a wall `velocity` or `velocity_field` makes a static
  wall with a prescribed velocity: the geometry and the particles do not move and no sliding is implied; a lid is
  `diffuse_wall(Tw; velocity = (w, 0.0))`, not a `Moving` piece (new section "Prescribed wall velocity is not wall motion").

- Docs: the page "Simulation Engine" states the mass precision of a run: collisions and conservative walls conserve
  mass to round-off of the run's precision (a few eps per implicit stage; roughly 1e-5 relative over a few hundred
  steps in `Float32`, roughly 1e-13 in `Float64`, measured on one periodic 2-D BGK lattice), so budgets tighter than
  that need `Float64`.

### Fixed

- Open-flow sections now integrate over the full span height with the trapezoid rule: the two span endpoints are
  sampled and weighted `dy / 2`, the interior samples keep weight `dy = H / (section_samples + 1)`. Before, the
  endpoints were left out, so `integrated_density` covered only `H * section_samples / (section_samples + 1)` and the
  mass-weighted `mean_velocity` of a Poiseuille inflow was too high by `1 / (section_samples + 1)` (1.2 % for the
  default 81 samples: 0.20244 instead of 0.2 for a parabola with peak 0.3, independent of the resolution). A
  stopping rule with `velocity_rtol` below 1.2 % (it has no default) could then never be met and steady runs
  reported `converged = false`. Now the quadrature of exact parabola samples at constant density is low by
  `1 / (section_samples + 1)^2` (0.015 %); the section values still carry the error of the local fit to the donor
  field, which near a wall on a coarse cloud can be larger. `mass_flux` changes by the fitted wall momentum (zero
  for exact no-slip data, not necessarily for the fit); `integrated_density` now includes the wall density and
  grows by about `1 / section_samples`. The density and velocity extrema and the peak ratio are unchanged. A
  non-positive or non-finite fitted density at a span endpoint makes that section's `mass_flux`,
  `integrated_density` and `mean_velocity` NaN, so the diagnostics are invalid and the run is not steady. The
  fields and their order are unchanged; each section needs two more fitted points, so setup also checks stencil
  support at the span endpoints. A run resumed from a checkpoint written before this change keeps the old section
  values in its history and appends new ones; start a fresh run for a consistent history.

## 0.10.4 - 2026-12-23

### Added

- Select `diffuse_wall(Tw; conservative = :mirror_handback)` on every physical wall of a closed,
  static single-gas BGK vessel to retain reconstructed mirror shear and conserve MLS mass.
  Supports Rusanov and AlignedRusanov with the corresponding HyperCloudCore wall faces.
  Requires fixed temperature and full accommodation.
  The opt-in mode has its own run and checkpoint identity. Existing boolean options retain their
  identities, and sliding pairwise walls still warn about the measured 16.7 % shear deficit.

### Fixed

- Reject inconsistent diffuse-wall closure flags at construction and require the Core
  hand-back hook before enabling the mode. Report incompatible hand-back run parameters
  before setup when the boundary map is available directly.

## 0.10.3 - 2026-12-23

### Added

- BGK and BGK mixture walls accept `velocity_field` for prescribed tangential sliding on a static patch.
  Use `RigidWallRotation` in a named `:Grid_bc` assignment. Fields enter the run identity and are sampled
  at ghost feet for reflection and conservative emission, and at surface quadrature points for kinetic traction.
  Conservative fields require full accommodation and a fixed wall temperature.
- The conservative pair-closure warning also detects tangential sliding prescribed by a velocity field.

### Fixed

- Avoid a Julia compiler crash when evaluating a partially accommodating mixture wall with a prescribed velocity field
  on a six-node-per-axis velocity grid.

## 0.10.2 - 2026-12-22

### Added

- Warn once per run when the conservative pair closure is used with a tangentially sliding diffuse wall.
  A constant-speed lid in a free-molecular periodic channel gave shear 16.7 % below the discrete reference.
  See the Walls and Moving Boundaries page in the documentation for measured errors and alternatives.
- Block BGK runs with `:PDE_devices` support pairwise conservative diffuse walls with full accommodation and prescribed static faces, using the corresponding HyperCloudCore support.
- Record static tagged patch force and torque at snapshots through `:patch_loads`, with checkpoint support on point, block and split block runs.
- Patch loads require a HyperCloudCore release containing `PatchLoad` and `prepare_patch_loads!`. Raise the Core compat bound to that release before shipping HyperCloud. Patch checkpoints store definitions and samples under `patch_loads`, separate from the per-particle `fields`. Replace any patch checkpoints from the earlier development layout. Resume checks the patch definitions and sample widths. Generated load statistic names are reserved when the corresponding patch is requested.
- The new `:Boundary_open_flow` configuration key is a minor feature for static 2-D single-gas BGK block runs.
  It requires the accompanying HyperCloudCore static fit rows. Velocity-inlet and pressure-outlet
  ghosts update at fixed intervals from interior moments. Device runs reduce and write the blocks on device,
  runs with multiple parts exchange only the stencil donors’ moments, and checkpoints preserve the update schedule
  and history while rebuilding stencils from the restored cloud.

## [0.10.1] - 2026-12-21

### Added

- CAD grid builds report missing active ghosts, crossing neighbours and suspect mirror fits by surface patch. Use
  `:Grid_geometry_check` and `:Grid_geometry_options` to configure the host check. Numeric boundary conditions
  carry the same labels as named ones. A tag shared by several owners, including unnamed boundaries,
  is labelled ambiguous. The minimum HyperCloudCore version is 0.12.3, which runs the preflight by default
  for mesh grids.
  Configurations without the new keys keep their hashes.

- Geometry from CAD files (page "Geometry from CAD Files"; needs HyperCloudCore 0.12 for the shapes). Readers
  (standard library only) for Gmsh MSH 2.2 and 4.1 ASCII (3-node triangles in 3-D, 2-node lines in the plane `z = 0`
  in 2-D; one patch per physical group, named by `$PhysicalNames`; optional `"cad_normal"` and
  `"cad_principal_curvatures"` blocks supply CAD normals and curvatures) and STL, ASCII and binary (one
  patch per `solid`, corners welded within `weld` × the bounding-box diagonal): `read_surface_mesh`. Binary MSH, other
  versions (including 2.0 and 2.1), volume-only files, and quadrangle or higher-order boundary elements are refused.
  When the mesh uses physical groups, each retained boundary element must belong to exactly one. The MSH reader
  checks counts, IDs, coordinates and connectivity with file and line diagnostics, including references to missing
  entities (including bounding entities) when an MSH 4.1 file supplies an entity table, and CAD normals or
  curvatures that reference missing elements. STL uses a global welding tolerance
  that can merge distinct close features. `surface_mesh(name; scale, tag_offset, …)` in a `:Grid_shape` string builds the
  `TriangleSurface` / `PolylineShape` of a file named in the new key `:Grid_surfaces => Dict(name => SurfaceFile(path))`
  (tags = `tag_offset` + patch number; units only through `scale`). Scripts pass a `SurfaceFile` explicitly. HyperCloudCore's mesh
  checks are the load checks; their `MeshDefectError` names the file, the scale and the patches.
- Gmsh `$ElementNodeData` CAD samples are preserved in triangle and segment corner order. With HyperCloudCore
  0.12.2 or later, `surface_mesh` supplies the corner curvatures to the shape so each side of a tangent seam
  keeps its own curvature. Parameter identities of constructed shapes include corner curvature when present,
  preserving the existing digest encoding otherwise.
- A `SurfaceFile` reads the file once and is identified in the parameters by the SHA-256 digest of its bytes and their
  count (`SurfaceFile(sha256=…, size=…)`), not by its path: the same content under another path has the same hash
  (sweeps, results and checkpoints), a changed vertex another. A path containing a symlink is resolved before
  reading. The run uses the immutable snapshot captured by `SurfaceFile`, and each shape caller gets its own copy.
  Direct CAD calls are blocked process-wide during runs and domain builds, including in Polyester workers and
  motion callbacks. Concurrent runs have separate registries. Resolve registered meshes before entering batch loops.
  A checkpointed run resumes after the file moved when its content is identical.
- Boundary conditions by name: `:Grid_bc` may be a `Dict` with `String` keys, `"bracket"` (every patch of a surface),
  `"bracket/inlet"` (a patch by name), `"bracket/3"` (by number) and `"7"` (a tag), resolved to the tags when the
  domain is built. An explicit tag overrides a patch, and a patch overrides a whole surface. Unknown and duplicate
  names list the available names. Named conditions follow final tags, including integer `Tagged` wrappers, and reject
  tags shared with boundaries outside the selection. Existing configurations without file reads or named boundary
  conditions keep their hashes and results.

- Parameter identities (PDEStudioCore's `param_identity`) for HyperCloudCore 0.12's `Cylinder`, `Extruded`,
  `PolylineShape` and `TriangleSurface`, so configurations with these shapes can be hashed, stored and cached
  (`@sim`, `run_all_simulations`, PDEStudio); before, `calculate_hash` refused them. `Cylinder` and `Extruded` are
  identified by their fields. A mesh is identified by its precision, its vertex and element counts and a SHA-256
  digest of its stored input (vertices, elements, tags, CAD normals and curvatures, crease angle, `smooth_normals`;
  little-endian bytes in a fixed order with length prefixes), independent of the form the input was given in and of
  the session. The identity determines the geometry for a crease angle given as a `Float64` (the supported way: a
  more precise angle is narrowed before hashing, while HyperCloudCore derives the sharp edges from the angle as given,
  so a `BigFloat` angle can differ at the same identity). Supported precisions are `Float32` and `Float64`, and the
  configuration hash needs a 64-bit Julia. Hashes of configurations without these shapes are unchanged. New
  dependency: the standard library `SHA` (`[compat]` `0.7, 1`).

- `:Flux_shared_wall_tags` selects conservative diffuse box faces that share an emission density, bringing the
  near-lid Couette speed from `0.703` to `0.980` times the lid speed. `:Scheme_conservative_plain_weights` projects
  the cached linear divergence weights for streamed MUSCL on static, non-adaptive clouds, conserving the flux
  across plain interior pairs. Existing configurations retain their hashes. The options require a HyperCloudCore
  release carrying both features.

### Changed

- Docs: the page "Geometry from CAD Files" points to the external converter
  [cad2surf](https://github.com/industrial-math/cad2surf) (its own repository, installed with uv) and states the
  MSH format contract HyperCloud's readers rely on: MSH 2.2/4.1 ASCII surface elements, physical groups as named
  CAD faces, optional `cad_normal`/`cad_principal_curvatures` blocks, units through `scale`, outward orientation;
  the JSON sidecar is not read.
- Docs: the Walls page documents a known limit and two optional fixes. A moving diffusive conservative wall on
  a jittered cloud with the pairwise closure drives the adjacent gas to about 0.70 of the wall speed.
  `:Flux_shared_wall_tags` fixes the speed, and `:Scheme_conservative_plain_weights` brings the mass drift to
  round-off. The page gives their measured costs and when to enable them. Defaults are unchanged: both options
  are off.
- Fully diffuse walls at a prescribed temperature on split BGK states exchange sums of the incident mass
  flux per ghost and species for bits-type precisions. Gas-temperature walls keep the row exchange because
  regrouping gas moments can switch a cold fit between Maxwellian emission and mirroring.
  Requires HyperCloudCore 0.11.2 or later.

- Split BGK runs support moving boundary pieces and free bodies. Requires HyperCloudCore 0.11.2 or later.

### Fixed

- Fix tilted wall normals in 3-D Gmsh meshes. When CAD corner normals disagree at a vertex, the shape uses
  geometric fan normals there and retains agreeing CAD normals elsewhere. With Core 0.12.2 or later, 3-D
  per-element curvature stays on its own triangle at conflicts in normals or curvature, including uniform
  curvature. This can change 3-D results and the digest of affected constructed shapes. File-based
  configurations keep their hashes. Recompute affected cached
  runs and start them with a fresh checkpoint directory or move their old checkpoints aside.
  At spacing 0.04 in the cylinder channel, the 3-D to 2-D drag ratio at step 300 improved from 0.896 to 1.034.
- Split BGK runs reject active MOOD diagnostics before building device parts or fitting their initial conditions.
- Errors for missing or unknown equation and initial-condition names identify the configuration keys `:PDE_name` and `:IC_name`.
- `:Kinetic_epsilon` is checked after its conversion to `:T`: a negative value (anti-relaxation), NaN, and a positive
  value that underflows to zero in `:T` (e.g. `1e-50` in `Float32`, which became the stiff limit without notice) raise
  an `ArgumentError` naming the key and the value. `0` (the stiff limit, also given as `-0.0`, which had a reciprocal
  of `-Inf`) and `Inf` (no relaxation; the source is zero and the implicit solve returns its input) stay valid.
  Default parameters and their hashes are unchanged.
- The planar Burgers reference (`Riemann`/`SRiemann` data, t > 0) computes the signed distance to the plane like the
  sharp `Riemann` initial condition (summed without `dot`, whose fused multiply-add rounds differently). Before, on an
  oblique stationary shock (`uL = 1`, `uR = -1`, n = (0.6, 0.8) and (0.3, 0.5, 0.7)), where the reference equals the
  initial condition for all t, 11–14 % of the sampled points on the plane and up to 3 ulps off it got the other state
  (e.g. the left state at points the initial condition puts on the plane, i.e. on the right), in Float32 and Float64;
  now none. Reference values change only at points within round-off of the interface (or of a fan edge).

### Documentation

- Document HyperCloudCore's narrower automatic launch width for 2-D MUSCL (order 1 or 2) block runs whose gradient
  scratch exceeds one kinetic state (measured: the 256-component wave and lid cavity).
  At 16 blocks per launch, the measured wave and conservative lid cavity used 3.50 and 3.39 GiB, down from
  4.00 and 3.81 GiB at 32 blocks. The measured median step times were as fast or faster. Set
  `:PDE_blocks_per_launch => 32` to recover the previous width with eight components per block.
- Document measured BGK time steps from the Taylor fit and cached slot weights on a periodic unit square.
  With exponential weights (α = 1, R = 2.5 Δx), jitter 0.2 Δx (seed 42), streamed MUSCL2 with hard
  Venkatakrishnan limiting, a 16² velocity grid on [−4, 4]², and block width 8, the Taylor fit gave steps
  0.40 % and 0.83 % larger on the 24² and 48² clouds, respectively. The 32² cloud gave +0.24 %, and the
  24² cloud at R = 3.5 Δx gave −0.31 %.

## [0.10.0] - 2026-12-14

Needs HyperCloudCore 0.11 (the kernel form of wall operators and `_exact_sizes!`).

### Added

- A docs page "Time Step of Kinetic Runs": what `:Time_CFL` means for the BGK models, their measured stability
  limits (3.2–3.4 in 2-D, 5.7 in 3-D, 1.5 in 1-D for any relaxation time), the time error against the CFL number,
  and the recommended numbers (2.5 in 2-D, 4 in 3-D, 1 in 1-D). The meaning of the key is unchanged.
- A BGK run whose CFL number is above the measured limit of its dimension warns once when it starts.

### Changed

- The Newton fit of the single-gas BGK block collision factors its sums over the tensor velocity grid in two and three
  dimensions (five 1-D moments per axis: 48 instead of 4096 exponentials per Newton system for 16³ velocities), with
  the same iteration and the same positive energy multiplier without the Chu reduction as the full sums. A fit is
  accepted on the moments of the Maxwellian the collision emits, with the full sums and the same 64 eps as before
  (one sum over the velocities, after at most two Newton corrections on it); otherwise the full fit decides. The
  64 eps are an acceptance test, not the conservation itself: an accepted collision conserves mass, momentum and
  energy to about 100 eps. The test is measured with `main`'s summation order; with another order, or in exact
  arithmetic, the change of the moments of an accepted fit was measured at up to 80 eps on a 3-D cube with 16³
  velocities, where `main`'s own fit gives 59. Every fit the full iteration accepts is accepted; in about 0.2–0.3 % of
  cold, drifting states on shifted grids it also accepts a fit where `main`'s iteration stops short and refuses
  (those emitted moments pass the 64 eps test), so a run through such states takes a different collision decision
  there. The collision reduction on a B200 takes 12.4 → 0.79 ms per call on a 3-D cube of 24³ particles with 16³
  velocities (Float64) and 1.59 → 0.63 ms on a 2-D wave of 512² particles with 16² velocities (measured before the
  check of the emitted moments, which costs about one evaluation of the Maxwellian per fit). In the CPU comparison
  of the original tensor fit against the full fit, the 2-D periodic BGK wave (24² particles, 16² velocities,
  Float64) had a maximum absolute distribution difference of 2.22e-15 after 11 steps. Shifted velocity grids can
  give larger differences even when both fits accept. Mixtures, wall fits and the standard pipeline use the full fit.
- The example `bgk_1d_sod` runs at `:Time_CFL => 1.0` (was 0.2); the parameter hashes of its tasks change.
- Memory of kinetic block runs: the block runner sizes the buffers of a static run without adaptivity without
  growth headroom, including the scheme's first CFL calculation. Block initial conditions build the state in tiles
  of whole blocks. The tile buffer is at most 256 MiB unless a single block needs more, in which case it holds one
  block. With HyperCloudCore's storage plan of the stage arrays, a 3-D
  cube of 64³ particles with 16³ velocities in Float64 runs in 65 GiB on a B200. Results bit for bit unchanged.
- GPU: a fully diffuse wall (accommodation 1) reaches its kernels without the specular share of partial
  accommodation, and the small solve of the equilibrium Newton iteration is unrolled: the diffuse-wall kernels and
  the block reduce keep 0–0.6 kB of local memory per work item instead of 1–2 kB. `DiffuseWall`, its configs and
  hashes are unchanged; runs that call the Newton solve change at round-off (≤ 5e-14).
- GPU: diffuse walls with an accommodation below one select the reflected components with static indices and
  fit their Maxwellians through one Newton call site: the block wall apply keeps 0 B of local memory per work item
  instead of 1–2 kB, the reduce 0.1–0.3 kB instead of 0.6–1.2 kB. Two runs with such walls change in the last bit
  (≤ 5e-16); fully diffuse walls are unchanged. (#83)

Decided findings of the bug hunt (inputs that were silently wrong now raise an error):

- BGK on a grid without the Chu reduction (γ = (D + 2)/D): the equilibrium fit takes the exact discrete minimiser
  also where its energy multiplier is positive, so a collision conserves mass, momentum and energy there (an
  explicit evaluation lost 9.8 % of the mass and 29 % of the energy on a hot three-node state). Such a state means
  the velocity grid cannot hold the temperature: initial conditions warn (and now start from the distribution with
  the exact moments), and walls at such a temperature are refused as before.
- A moment fit that does not converge (residual above 64 eps) reports it instead of returning the closest
  equilibrium as if it had: the collision of that particle contributes nothing, an initial condition warns, a
  conservative wall pair exchanges nothing, and a gas-temperature or moving-wall ghost keeps the mirrored state.
- Custom BGK velocity nodes must be strictly increasing (`ArgumentError`; unsorted nodes gave a CFL bound of 1
  instead of 4).
- `:Kinetic_velocities` that do not reproduce the conserved state and the flux are refused (the set (2, −3) for
  Burgers gave the moment 1.04 and the flux 0 for u = 1).
- `:lambda` of a BGK mixture must have one row and one column per species (surplus entries were dropped); one
  species still takes a plain number.

### Fixed

Found in the bug hunt of 2026-12-09/10 (#85); each with a regression test.

- A mixture collision no longer creates mass when an exchange target lies outside a species' velocity grid: the
  particle's collision is skipped for that stage.
- A slip wall whose normal is slightly off an axis (beyond the accuracy of a computed normal) interpolates the
  specular reflection instead of taking the axis flip, which leaked mass; normals within round-off of an axis keep
  the exact flip.
- Gauss–Hermite velocity grids are exactly symmetric again (a nine-node grid was refused by specular walls).
- `Float32(5/3)` is recognised as the monatomic γ in 3-D (it switched on the Chu reduction).
- Custom relaxation-time models that implement the documented hook are accepted by `BGKEquation`.
- Euler: pressure, flux and wave speeds stay finite for large Float32 states (the squared momentum overflowed).
- Docs: the load of a free body comes from its ghosts' states (HyperCloudCore), what those hold for each wall
  operator, and the walls whose momentum exchange the load misses (kinetic slip walls, conservative walls).
- Kinetic relaxation: positive subnormal relaxation times no longer give NaN.
- A completed fixed-step run ends exactly at `tmax`.
- The planar Burgers rarefaction reference is independent of the scale of its normal.
- Runners: an invalid or `missing` equation name is logged like other build errors; namespace keys with multibyte
  characters work; a reused checkpoint handle starts a fresh run with a restart count of zero.

Decided findings of the bug hunt, each with a regression test:

- Free-body mixture runs are bitwise the same for every CPU thread count: the exponent of the discrete Maxwellian
  is summed in a fixed order (a SIMD dot product was reassociated differently per thread chunk, differences of
  7.6e-15). All BGK runs change at round-off (≤ 5e-14); evaluating a Maxwellian got about 40 % faster.
- Docs: a gas-temperature diffuse wall can exchange heat; accommodation 0 and a slip wall differ in the incident
  values.

## [0.9.1] - 2026-12-08

Needs the HyperCloudCore release with its pull requests #81 and #82.

### Changed

- GPU: `BGKEquation` gives its velocity grid to the kernels as device arrays (HyperCloudCore's `kernel_tables`), and
  the closures of the kernel paths are inlined: the block kernels of BGK and mixture runs no longer keep a copy of
  their arguments in local memory. With HyperCloudCore's dedicated wall kernels the conservative walls of a He–Ar lid
  cavity cost 1.32× the ordinary ones per step on a V100 instead of 2.4×. Block runs change at round-off
  (≤ 5e-14); hashes are unchanged. (#78, #79)

- Adapt.jl is a direct dependency (`Adapt = "4"`): HyperCloud defines `adapt_structure` methods for the kernel
  forms of its equations. It was loaded through HyperCloudCore already; nothing new is installed. (#79)

### Fixed

- A one-species `:bgk_mixture` with conservative walls in the standard pipeline threw a `MethodError` (an ambiguity
  in `wall_scale`). (#79)

## [0.9.0] - 2026-12-08

A breaking release that needs the matching breaking HyperCloudCore release. Results, data hashes and stored metadata of
existing configurations are unchanged (bitwise, except block runs at round-off ≤ 5e-14 and standard runs with fitted
walls at ≤ 2e-14); see *Migration* at the end of this section.

### Breaking

- `EquationRepresentation`, `Conservative` and the representation parameter of `EulerEquation` are removed
  (`EulerEquation{D, M, T}`, `EulerEquation(Val(D), T, gamma)`); `:PDE_representation` stays accepted
  (`:conservative` is ignored, anything else is an error naming the key), so stored hashes don't change. (#69)
- The exported `BONITO_*` / `CONFIG_*` `Ref`s are replaced by `set_bonito_server!(; url, port, proxy)` and
  `set_config_paths!(paths; root)`; `resolve_config_path`, `backup_config` and the helpers lose their unused module
  argument. (#69)
- `saveData!` and `equilibrium_block` are no longer exported; the `:Kinetic_save_relax` alias of `:save_relax` and the
  7-argument diffuse `block_wall_reduce` are removed. (#69)
- The block forms give their moments per block (`block_moments(eq, U, b)`, HyperCloudCore's hook); the range forms,
  the partial-type methods and `solve_equation(devs, …; partial_type)` are gone (`reduce_partial = (U, b) -> …`).
  (#70)
- The equations implement only the shifted bound `max_eigenvalue(eq, U, d, shift)`. (#71)
- Adapted to HyperCloudCore's `wave_speed`, `transport_speeds`, block builder and wall-face closure: HyperCloud's own
  `RusanovFlux`/`UpwindFlux` methods, `block_data`, the 4-argument `block_flux` and the wall pair functions are gone,
  and the hooks Core now derives are dropped (144 → about 100 methods on HyperCloudCore functions). (#64, #68)

### Added

- `run_simulation(params)`: one entry point that picks the physics from the parameters; `run_direct_simulation`,
  `run_kinetic_simulation` and `run_bgk_simulation` are aliases, and `:sim_func_name => :run_simulation` works.
  (#72)
- A precompile workload (PrecompileTools, a new dependency): the first run of a session takes 2–4 s instead of
  28–38 s for linear advection, BGK and block BGK, 15 s instead of 35 s for a 2-D Euler run with MOOD;
  precompilation takes about 55 s. (#72)
- `prim2cons` (moved from HyperCloudCore). (#69)
- Docs: Verification and Benchmarks pages, a Changelog page. (#67)

### Changed

- One run recipe for the five run paths (`_run(params, physics)`). (#63)
- The first run of a session no longer pays ~190 s of compilation (an inference barrier in the runner). (#66)
- BGK and mixtures share their moments, admissibility, Maxwellian blocks, wall flux balances, relaxation steps and
  snapshot store; IC values of the wrong length are an `ArgumentError` naming the key. (#65)
- `analytical_solution` of a mixture config warns and returns `nothing`. (#65)

### Fixed

- Runners, snapshot times, walls and input checks (A1 review of 0.8.7). (#61)

### Removed

- `NCRepresentation` and the `pre_solve_update!` import. (#62)

### Migration

| Old | New |
|:--|:--|
| `EulerEquation(Val(D), T, γ, Conservative())`, `Conservative`, `EquationRepresentation` | `EulerEquation(Val(D), T, γ)` |
| `HyperCloudCore.prim2cons` | `HyperCloud.prim2cons` |
| `HyperCloud.BONITO_LISTEN_URL[] = …` etc. | `set_bonito_server!(url = …, port = …, proxy = …)` |
| `HyperCloud.CONFIG_SEARCH_PATHS[]`, `CONFIG_ROOT_OVERWRITE[]` | `set_config_paths!(paths; root)` |
| `resolve_config_path(mod, name)`, `backup_config(mod, …)` | without the module |
| `:Kinetic_save_relax` | `:save_relax` |
| `saveData!`, `equilibrium_block` | internal (`HyperCloud.saveData!`, …) |
| `block_moments(bk, Y, N, nb, p, blocks)` | `block_moments(bk, U, b)` per block (Core sums) |
| `solve_equation(devs, …; reduce_partial, partial_type)` | `reduce_partial = (U, b) -> …` |
| `max_eigenvalue(eq, U, d)` methods | `max_eigenvalue(eq, U, d, shift)` |
| `ts.inner` | `ts.stages` |
| `HyperCloudCore._extract_order` | `scheme_order` |

## [0.8.8] - 2026-12-06

### Added

- Conservative diffuse walls on moving walls and free bodies: `diffuse_wall(T; conservative = true)` closes a wall pair in the frame of the wall, and `diffuse_wall(:gas; conservative = true)` is accepted (it was refused). The gas around the free L body in the lid-driven cavity keeps its mass to −0.025 % instead of gaining several percent (#59).

### Changed

- Requires HyperCloudCore 0.9.17.

## [0.8.7] - 2026-12-05

### Added

- Conservative diffuse walls (opt-in): `diffuse_wall(T; conservative = true)` with `:Grid_volumes => :mls` uses HyperCloudCore's wall faces, so a closed vessel keeps its content. Walls without the option, and their stored identity, are unchanged (#56).
- `:MOOD_relative_wall`, the share for rough components next to a boundary of the `:K` criterion, documented and tested with conservative walls (#57).

### Changed

- Requires HyperCloudCore 0.9.16.

## [0.8.6] - 2026-12-05

### Added

- Free rigid bodies: the load of the gas on a body (`stress_moments`/`wall_traction`) for Euler, BGK and the gas mixture, standard and block form; `diffuse_wall(:gas)`, a diffuse wall at the temperature of the gas; per-snapshot body statistics (`:body_x`, `:body_angle`, `:body_force`, `:body_torque`, …) and the trajectory of every step in `sim.metadata[:bodies]` (#52).

### Changed

- Requires HyperCloudCore 0.9.15.

### Fixed

- Diffuse walls of a gas mixture on blocks compile again for CUDA (a boxed variable from #52 made them fail with `InvalidIRError`) (#53).

## [0.8.5] - 2026-12-02

### Added

- The kinetic MOOD criterion `:MOOD_criterion => :K` for the BGK models, documented and tested, with its keys `:MOOD_relative`, `:MOOD_relax`, `:MOOD_flat`, `:MOOD_rough` (#49).
- Entropy and shock-sensor hooks of Euler and BGK (`specific_entropy`, `entropy_density`, …) for HyperCloudCore's MOOD criteria from the literature (NAD, `:SMIN`, entropy, shock-only), and their configuration keys (#50).

### Changed

- Requires HyperCloudCore 0.9.14.

### Fixed

- `:MOOD_diagnostics => true` on a method without MOOD stores no diagnostic fields instead of failing with a misleading message (#48).

## [0.8.4] - 2026-12-02

### Added

- `:MOOD_diagnostics => true` stores with every snapshot what MOOD rejected and why since the previous snapshot (snapshot fields such as `:mood_drops`) (#47).

### Changed

- Requires HyperCloudCore 0.9.13.

## [0.8.3] - 2026-11-30

### Added

- Euler implements HyperCloudCore's non-advective rate for the `:U3` MOOD criterion (`MOODu3`), which keeps smooth Euler flow at full order (#45).

### Changed

- Requires HyperCloudCore 0.9.12.

## [0.8.2] - 2026-11-28

### Changed

- `@sim name` and `@plot name` load configuration files with PDEStudioCore: the file must end with a `SimulationConfig` or a function without arguments, otherwise an `ArgumentError` (before, a function with default arguments was called with them, and other values were passed on) (#40, #42, #43).
- `@plot name` hands a function of the module to the studio as its blueprint (#43).
- Unset identity fields (`DiffuseWall` without a velocity, a domain without a shape) are listed as `Nothing`; stored texts and hashes are unchanged (#39).
- Requires PDEStudioCore 0.12 (was 0.5 to 0.11).

## [0.8.1] - 2026-11-25

### Added

- Configuration objects (`:Grid_bc`, `:Grid_shape`, `:Grid_domain` values) declare their parameter identity for PDEStudioCore 0.9; without it, every configuration with a `:Grid_bc` object fails there (#36).

### Changed

- `@sim` makes the configuration's own file the last of its `sources`; a file configuration that didn't list itself records one more source digest (#38).
- The particle management keeps the scheme's volumes of the Lagrangian content form after an event (#37).
- Requires HyperCloudCore 0.9.10; allows PDEStudioCore up to 0.11.

### Fixed

- A Float32 run whose time step had collapsed ended before `tmax` without a message; it now warns and sets `stopped_early` (#37).

## [0.8.0] - 2026-11-20

### Breaking

- `solve_equation` returns the run as a PDEStudioCore `LSimData` (snapshots, `metadata`, statistics) instead of `(xs, us, ts, k_step, elapsed_time)`; new configuration key `:snapshot_fields` stores per-particle grid arrays (default `(:volumes, :particle_orders)`) with every snapshot. Checkpoint files go to format 2. Run hashes change only where `:snapshot_fields` is given (#33).

### Changed

- MUSCL streams its divergence by default in the BGK block form: less memory (orifice 4.6 → 2.8 GB) and 16–23 % faster on GPUs (#30).
- The block forms tabulate their node speeds as block constants, so GPU flux kernels no longer copy the equation into local memory (#34).
- Requires HyperCloudCore 0.9.8.

### Fixed

- GPU fixes of the diffuse-wall reduction and the mixture collision on blocks (#29).

## [0.7.5] - 2026-11-19

### Added

- Checkpoints: `solve_equation(...; checkpoint = Checkpointing(path; every, key))` lets a killed run resume from a JLD2 file and end bit for bit like an uninterrupted run (#28).

### Changed

- Requires HyperCloudCore 0.9.7.

## [0.7.4] - 2026-11-19

### Changed

- Requires HyperCloudCore 0.9.6.

### Fixed

- `DiffuseWall` balances its returning flux at the wall point instead of the ghost's mirror point, which removes a first-order mass leak of diffuse walls out of equilibrium (#27).

## [0.7.3] - 2026-11-19

### Added

- `:PDE_blocks_per_launch` for the fused block stepper (default `:auto`) (#24).
- `:PDE_devices`: the BGK block form split over the devices of one node (#25, #26).

### Changed

- BGK block kernels inline their closures: the GPU flux pass is 4.5× faster (#23).
- Requires HyperCloudCore 0.9.5.

### Fixed

- `:PDE_devices` on GPUs (it had never run: missing `device_grid`, a scheme shared between devices) and checks of the configuration (#26).

## [0.7.2] - 2026-11-18

### Added

- `BGKMixture`: the multi-species BGK model (BBGSP collision operator) with `mixture_state`/`species_primitives`, through the existing pipeline in 1-D and 2-D (#19).
- The block form of the BGK models for HyperCloudCore's block pipeline (`BGKBlocks`, `MixtureBlocks`, key `:PDE_block_width`), with MOOD, moving grids, walls, adaptivity, device storage and the memory limit (#20, #21, #22).

### Changed

- Requires HyperCloudCore 0.9.4.

## [0.7.1] - 2026-11-17

### Changed

- Requires HyperCloudCore 0.9.1.

### Fixed

- BGK on moving grids dissipates each velocity with its own relative speed in the ALE and Lagrangian frames, instead of the largest one; contacts on Lagrangian particles are no longer smeared (#17).

## [0.7.0] - 2026-11-16

### Breaking

- Requires HyperCloudCore 0.9, whose changed defaults (ghost gradients, interior-only volumes, jitter at walls) reach users through the reexport; allows PDEStudioCore 0.5 or 0.6 (#15).

### Added

- Wall operators for HyperCloudCore's `MirrorBC`: `SlipWall` (Euler, BGK specular) and `DiffuseWall` (BGK), with `slip_wall`/`diffuse_wall`, and a 1-D piston example.
- The slip wall takes the normal momentum along accelerating, rotating and curved walls: a gas at rest around a spinning disc stays at rest to round-off (#13).
- Mass-conserving BGK specular reflection off the velocity grid; a `:finite` flag in the run metadata.

### Changed

- A repeated `@sim` option is an `ArgumentError`.

## [0.6.1] - 2026-11-10

### Added

- Every runner stores run information (HyperCloudCore version, backend, float type, steps, time reached, `:stopped_early`) in the dataset's `metadata` (#10).
- `@sim name key = value ...` passes options to `run_all_simulations` and returns its `RunSummary` (#10).

### Changed

- Requires PDEStudioCore 0.5.

## [0.6.0] - 2026-11-06

### Breaking

- `create_method` uses `:AlignedRusanov` as the default flux, and the master method dictionary uses the SSP tableaus (`:SSP332`, `:PRSSP3`, `:RK4SSP`) instead of `:ARS222`/`:ARS233`/`:RK4`; this changes the parameters, and so the hashes, of the built-in methods.
- Requires HyperCloudCore 0.8.

### Added

- `ARS222MUSCL2` in the master method dictionary; exact Euler Riemann solution with vacuum generation.

### Changed

- The time loop detects blow-ups from the stored state, warns when a run stops early, stops on an infinite CFL number and rejects `snapshots = 0`; BGK `tau = 0` projects onto the equilibrium and `tau < 0` is rejected; unsupported PDE representations raise an `ArgumentError`.

## [0.5.1] - 2026-10-27

### Added

- The BGK model (`BGKEquation`: discrete velocity model with Chu reduction, conservative discrete Maxwellian), its relaxation source term, `run_bgk_simulation` and the `bgk_1d_sod` example.

## [0.5.0] - 2026-10-21

### Changed

- Requires HyperCloudCore 0.7 (no other change).

## [0.4.0] - 2026-10-18

### Added

- GPU runs: the runners place grid, scheme and stepper on the device of the execution backend (`set_backend!`, `storage_for`, `with_backend`); run hashes are unchanged.
- `set_memory_limit!`: the runners reserve every buffer of a run once and record the reservation in the statistics.
- Euler `is_admissible` (positive density and pressure) for the MOOD PAD; a CPU-vs-GPU runner benchmark.

### Changed

- Requires HyperCloudCore 0.6.2.

### Fixed

- The PDE methods extend `HyperCloudCore.fluid_velocity` instead of shadowing it, so the Lagrangian movers work; particles exactly on a `Riemann` interface get a deterministic side.

## [0.3.0] - 2026-10-14

### Changed

- Requires Julia 1.12 (Julia 1.10 dropped) and PDEStudioCore 0.4.
- Initial conditions carry a concrete element type; the shipped examples (`advection_2d`, `burgers_kinetic`) run again; a time stepper without a divergence interpolator no longer fails.

## [0.2.0] - 2026-10-13

### Added

- First registered release of the physics and workflow layer split off HyperCloudCore: linear advection, Burgers and Euler equations, kinetic relaxation source terms, initial conditions, `build_equation` and the reference solutions, the runners `run_direct_simulation` and `run_kinetic_simulation`, the `@sim`/`@plot`/`@backup` macros and the built-in examples. Requires HyperCloudCore 0.5.1 and PDEStudioCore 0.3.

[Unreleased]: https://github.com/industrial-math/HyperCloud.jl/compare/v0.9.1...HEAD
[0.9.1]: https://github.com/industrial-math/HyperCloud.jl/compare/v0.9.0...v0.9.1
[0.9.0]: https://github.com/industrial-math/HyperCloud.jl/compare/v0.8.8...v0.9.0
[0.8.8]: https://github.com/industrial-math/HyperCloud.jl/compare/v0.8.7...v0.8.8
[0.8.7]: https://github.com/industrial-math/HyperCloud.jl/compare/v0.8.6...v0.8.7
[0.8.6]: https://github.com/industrial-math/HyperCloud.jl/compare/v0.8.5...v0.8.6
[0.8.5]: https://github.com/industrial-math/HyperCloud.jl/compare/v0.8.4...v0.8.5
[0.8.4]: https://github.com/industrial-math/HyperCloud.jl/compare/v0.8.3...v0.8.4
[0.8.3]: https://github.com/industrial-math/HyperCloud.jl/compare/v0.8.2...v0.8.3
[0.8.2]: https://github.com/industrial-math/HyperCloud.jl/compare/v0.8.1...v0.8.2
[0.8.1]: https://github.com/industrial-math/HyperCloud.jl/compare/v0.8.0...v0.8.1
[0.8.0]: https://github.com/industrial-math/HyperCloud.jl/compare/v0.7.5...v0.8.0
[0.7.5]: https://github.com/industrial-math/HyperCloud.jl/compare/v0.7.4...v0.7.5
[0.7.4]: https://github.com/industrial-math/HyperCloud.jl/compare/v0.7.3...v0.7.4
[0.7.3]: https://github.com/industrial-math/HyperCloud.jl/compare/v0.7.2...v0.7.3
[0.7.2]: https://github.com/industrial-math/HyperCloud.jl/compare/v0.7.1...v0.7.2
[0.7.1]: https://github.com/industrial-math/HyperCloud.jl/compare/v0.7.0...v0.7.1
[0.7.0]: https://github.com/industrial-math/HyperCloud.jl/compare/v0.6.1...v0.7.0
[0.6.1]: https://github.com/industrial-math/HyperCloud.jl/compare/v0.6.0...v0.6.1
[0.6.0]: https://github.com/industrial-math/HyperCloud.jl/compare/v0.5.1...v0.6.0
[0.5.1]: https://github.com/industrial-math/HyperCloud.jl/compare/v0.5.0...v0.5.1
[0.5.0]: https://github.com/industrial-math/HyperCloud.jl/compare/v0.4.0...v0.5.0
[0.4.0]: https://github.com/industrial-math/HyperCloud.jl/compare/v0.3.0...v0.4.0
[0.3.0]: https://github.com/industrial-math/HyperCloud.jl/compare/v0.2.0...v0.3.0
[0.2.0]: https://github.com/industrial-math/HyperCloud.jl/releases/tag/v0.2.0
