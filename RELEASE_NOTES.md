# Release notes

Short notes for each release: what to check before upgrading and what is new. The [changelog](CHANGELOG.md) has the
full list with measurements and the reasoning; the engine
[HyperCloudCore.jl](https://github.com/industrial-math/HyperCloudCore.jl) has its own notes. Before 1.0 a minor
release may break.

## Unreleased

- New run key `:Wall_conservation`. `:auto` closes every diffuse wall left at the default with mirror hand-back where
  possible, otherwise with the pair closure or mirror-only (a log line gives the reason), and projects the plain
  weights up to `:Wall_conservation_max_rows` rows. Above it hand-back runs with unprojected plain weights: where the
  plain pairs are not reciprocal (jittered clouds) mass leaks through them and a warning gives the measured defect; on
  a reciprocal lattice an info line gives the measured defect.
  `:strict` has no fallback and no row limit: hand-back with projected plain weights, or an error. Both set the needed
  scheme keys, leave walls with an explicit closure and walls on unused tags as they are, and store the `:bgk_mass` and
  `:bgk_mass_drift` statistics with a mass-drift line at the end (a warning above 1e-3 in a closed domain; nothing is
  stored without stored volumes, with kept ghosts or with `:save_relax`). Without the key nothing changes: no hash,
  log, statistic or result. `conservative = :mirror_only` keeps a mirror-only wall under the switch. The `:auto` path
  without the projection needs HyperCloudCore >= 0.12.6.
- New run-time warnings for wall set-ups that run without an error but give a wrong result or no wall mass balance:
  the pair closure (`conservative = true`) in 2-D/3-D (wrong tangential wall momentum, also at walls at rest; replaces
  the sliding-wall warning), plain weights with mirror-only walls only, the pair closure with Shepard volumes, and
  pair-closed walls next to mirror-only walls. Nothing else changes, no hashes. The wall guide starts with a "Which
  wall closure?" table. See the [changelog](CHANGELOG.md).
- Mixture runs store the new statistic `:collisions_skipped` (per snapshot, the particles whose collision is switched
  off because a species' state is not physical or a pair Maxwellian does not fit on the velocity grids) and warn once
  at the end of the run when it is non-zero, e.g. for a too narrow heavy-species grid. The solution and the hashes are
  unchanged; mixture datasets gain this one key. See the [changelog](CHANGELOG.md).
- `conservative = :mirror_handback` walls now work with open faces (`FixedDirichlet()`, `OutflowBC()`), e.g. a
  channel between reservoirs. Mass is conserved up to the flux through the open faces. The "Which wall closure?"
  table and the warnings now recommend hand-back for such channels with static walls. Needs the matching
  HyperCloudCore release.
- Open-flow section metrics include the span endpoints (trapezoid rule): `mean_velocity` of a Poiseuille inflow
  is no longer 1.2 % high and the steady stopping rule can converge; `integrated_density` now covers the full height.

## 0.10.3 - 2026-12-23

- Use `diffuse_wall(Tw; velocity_field = RigidWallRotation(center, omega))` on a static patch
  to prescribe rotation. Use full accommodation and a fixed temperature with `conservative = true`.
- Partially accommodating mixture walls with prescribed velocity fields avoid a compiler crash on six-node velocity grids.
- Conservative pair closure also warns about tangential sliding prescribed by a velocity field.

## 0.10.2 - 2026-12-22

- Runs warn when conservative wall pairs can underpredict shear at a sliding diffuse wall. See the
  [wall guide](docs/src/walls.md) for mirror-only walls and the shared planar closure.
- `:PDE_devices` supports pairwise conservative diffuse walls with full accommodation and prescribed static faces.
- Record static tagged patch force and torque at snapshots through `:patch_loads`, with checkpoint support on point, block and split block runs.
- Requires the HyperCloudCore release with `PatchLoad` and `prepare_patch_loads!`. Patch checkpoints validate the original definitions on resume. The checkpoint stores patch series separately from snapshot fields.
- Lagged velocity inlets and pressure outlets are a minor feature for 2-D BGK block runs, including split
  device runs. The new `:Boundary_open_flow` configuration key requires HyperCloudCore's new static fit
  rows. The update history includes fluxes, pressure probes and optional tagged wall force.

## 0.10.1 - 2026-12-21

- HyperCloudCore 0.12.3 or later is required. `:Grid_geometry_check` defaults to `:warn` for meshes,
  adding a host check to existing CAD grid builds. Set it to `:off` to skip that setup cost,
  or `:strict` to stop on warnings, including unresolved probes. `:Grid_geometry_options`
  sets diagnostic thresholds.

- **Geometry from CAD files** (HyperCloudCore 0.12): Gmsh MSH 2.2/4.1 ASCII and STL surface meshes become shapes with
  `surface_mesh("name"; scale, tag_offset)` in `:Grid_shape`, the files named in the new key
  `:Grid_surfaces => Dict("name" => SurfaceFile(path))`. A run is identified by the file's content, not its path.
  Create `SurfaceFile` before starting simulations. Direct CAD calls are blocked across the Julia process during
  a run or domain build. Resolve registered meshes before entering batch loops. In standalone scripts, call
  `surface_mesh(SurfaceFile(path))`. `:Grid_bc` can name the mesh's patches (`"name"`,
  `"name/patch"`, `"name/3"`), with explicit tags such as `"7"` taking precedence. A named condition requires
  tags exclusive to its selection. The MSH reader accepts versions 2.2 and 4.1 only. New exports are
  `SurfaceFile`, `surface_mesh` and `read_surface_mesh`.
- With HyperCloudCore 0.12.2 or later, Gmsh per-corner CAD curvature stays on its own side of a tangent seam.
  The digest of a constructed mesh shape includes the corner curvatures when present. File-based keys still
  identify the captured bytes and keep their hash, so recompute cached runs that used averaged corner curvature, and
  give an interrupted run of such a file a fresh checkpoint directory (or move its old checkpoint aside): the old
  checkpoint has the same key and would restore the averaged wall curvatures.
- Shared vertices with conflicting 3-D Gmsh CAD normals now use geometric fan normals. With Core 0.12.2 or later,
  per-element curvature stays on its own triangle at conflicts in normals or curvature, including uniform curvature.
  Results can change for affected 3-D CAD meshes.
  File-based keys keep their hashes, so recompute affected cached results and use a fresh checkpoint directory
  or move the old checkpoint aside. Affected prebuilt shapes get a new digest.
- Configurations with HyperCloudCore 0.12's `Cylinder`, `Extruded`, `PolylineShape` or `TriangleSurface` can be
  hashed and cached (`@sim`, PDEStudio); a mesh is identified by a SHA-256 digest of its content (exact for
  `Float32`/`Float64` input and a `Float64` crease angle; other precisions are not supported, and hashing needs
  64-bit Julia). New dependency: the standard library `SHA`. Hashes of existing configurations are unchanged,
  except for directly supplied shapes whose CAD data changed (file-based keys keep their hashes).
- Use `:Flux_shared_wall_tags` to improve near-lid speeds on fixed conservative diffuse boxes and
  `:Scheme_conservative_plain_weights` to conserve interior fluxes with streamed MUSCL and a linear divergence
  fit on static clouds. The options require a HyperCloudCore release carrying both features.
- Split BGK runs exchange compact per-ghost sums for fully diffuse walls at prescribed temperatures with
  bits-type precisions. Gas-temperature walls keep the row exchange to preserve cold-fit decisions.
  Split runs also support moving pieces and free bodies. Needs HyperCloudCore >= 0.11.2.
- HyperCloudCore's narrower default launch width for 2-D block runs with MUSCL order 1 or 2 and few velocity
  components saves memory (measured: the 256-component wave and lid cavity; larger states keep the former width).
  Median steps were as fast or faster in the measured wave and lid cavity. Set `:PDE_blocks_per_launch => 32`
  for the previous width with eight components per block when using a Core release with this rule.
- Diagnostics for missing or unknown equation and initial-condition names point to `:PDE_name` and `:IC_name`.
- **Stricter input:** `:Kinetic_epsilon` must be `>= 0` in the run's precision; a negative value, NaN or a positive
  value that is zero in `:T` raises an error. `0` (stiff limit) and `Inf` (no relaxation) remain valid.
- The kinetic time-step page reports measured Taylor-fit steps 0.40 % and 0.83 % larger than cached-weight
  steps on periodic 24² and 48² BGK clouds at R = 2.5 Δx. Other cloud sizes and radii give different results.

## 0.10.0 (2026-12-14)

Needs HyperCloudCore 0.11 (kernel form of wall operators, `_exact_sizes!`; its own notes list what changes there).

**Check before upgrading**

- **Stricter inputs:** these now raise an error, where they were silently wrong before:
  - custom BGK velocity nodes that are not strictly increasing;
  - `:Kinetic_velocities` that do not reproduce the conserved state and the flux;
  - a BGK mixture `:lambda` without one row and one column per species.
- **Warnings instead of silence:** a moment fit that does not converge (residual above 64 eps) is reported: the
  particle's collision contributes nothing, an initial condition warns. BGK on a grid without the Chu reduction
  whose temperature the velocity grid cannot hold warns at the initial condition. A BGK run above the measured CFL
  limit of its dimension warns once at the start.
- **Changed results:** BGK runs without the Chu reduction now conserve mass, momentum and energy in the collision
  (an explicit evaluation lost 9.8 % of the mass on a hot three-node state). All BGK runs change at round-off
  (at most 5e-14): the Maxwellian exponent is summed in a fixed order, so free-body mixture runs no longer depend on
  the thread count.
- **Collision decisions:** the Newton fit of the single-gas BGK block collision is factored over the velocity grid in 2-D and 3-D. Every fit the full iteration accepts is still accepted, but in about 0.2–0.3 % of cold, drifting states on shifted grids it also accepts a fit where the old iteration stopped short and refused, so such a run takes a different collision decision there. An accepted collision conserves mass, momentum and energy to about 100 eps (the 64 eps is an acceptance test). Mixtures, wall fits and the standard pipeline use the full fit. (#90)
- **Hashes:** the example `bgk_1d_sod` runs at `:Time_CFL => 1.0` (was 0.2), so the hashes of its tasks change.

**New**

- Docs page "Time Step of Kinetic Runs": what `:Time_CFL` means for BGK, the measured stability limits (3.2–3.4 in
  2-D, 5.7 in 3-D, 1.5 in 1-D) and recommended numbers (2.5, 4, 1). The meaning of the key is unchanged.

**Faster and smaller (kinetic block runs)**

- The collision reduction of single-gas BGK takes 12.4 → 0.79 ms per call on a 3-D cube of 24³ particles with 16³ velocities (B200, Float64), and 1.59 → 0.63 ms on a 2-D wave of 512² particles. (#90)
- The block runner sizes the buffers of a static run without adaptivity exactly and builds block initial conditions in tiles of whole blocks; with HyperCloudCore's storage plan a 3-D cube of 64³ particles with 16³ velocities runs in 65 GiB on a B200. Results bit for bit unchanged. (#91)

**Fixed**

- A mixture collision no longer creates mass when an exchange target lies outside a species' velocity grid.
- A slip wall whose normal is slightly off an axis no longer leaks mass.
- Gauss–Hermite velocity grids are exactly symmetric again; `Float32(5/3)` is recognised as the monatomic γ in 3-D;
  Euler stays finite for large Float32 states; subnormal relaxation times no longer give NaN.
- A completed fixed-step run ends exactly at `tmax`; checkpoint handles, equation-name errors and multibyte namespace
  keys in the runners behave.
- GPU: diffuse walls and the equilibrium solve keep little or no local memory per work item (0–0.6 kB instead of
  1–2 kB). Results change at round-off.

## 0.9.1 (2026-12-08)

- GPU: BGK gives its velocity grid to the kernels as device arrays and the kernel closures are inlined; conservative
  walls of a He–Ar lid cavity on a V100 cost 1.32 times the ordinary ones instead of 2.4. Round-off changes only.
- `Adapt` is a direct dependency; a one-species `:bgk_mixture` with conservative walls no longer throws.

## 0.9.0 (2026-12-08)

A breaking release matching HyperCloudCore 0.10.0; results, hashes and stored metadata of existing configurations
are unchanged (bitwise, except block runs at round-off). The migration table is in the
[changelog](CHANGELOG.md#090---2026-12-08).

- `EquationRepresentation` and `Conservative` are removed; the `BONITO_*` / `CONFIG_*` refs become
  `set_bonito_server!` and `set_config_paths!`; `saveData!`, `equilibrium_block` and `:Kinetic_save_relax` are gone;
  block forms give their moments per block; equations implement `max_eigenvalue(eq, U, d, shift)` only.
- New: `run_simulation(params)` as the one entry point, and a precompile workload (first run of a session 2–4 s
  instead of 28–38 s for linear advection and BGK).
