# Release notes

Short notes for each release: what to check before upgrading and what is new. The [changelog](CHANGELOG.md) has the
full list with measurements and the reasoning; the engine
[HyperCloudCore.jl](https://github.com/industrial-math/HyperCloudCore.jl) has its own notes. Before 1.0 a minor
release may break.

## Unreleased (planned 0.10.0, with HyperCloudCore 0.11)

Needs the HyperCloudCore release that follows 0.10.1 (kernel form of wall operators; its own notes list what changes
there).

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
- **Hashes:** the example `bgk_1d_sod` runs at `:Time_CFL => 1.0` (was 0.2), so the hashes of its tasks change.

**New**

- Docs page "Time Step of Kinetic Runs": what `:Time_CFL` means for BGK, the measured stability limits (3.2–3.4 in
  2-D, 5.7 in 3-D, 1.5 in 1-D) and recommended numbers (2.5, 4, 1). The meaning of the key is unchanged.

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
