# HyperCloud.jl

Physics and workflow layer on top of HyperCloudCore.jl: equations (linear advection,
Burgers, Euler), initial conditions, kinetic relaxation source terms, config-driven
builders, the simulation runners and the `@sim`/`@plot`/`@backup` macros. Reexports
HyperCloudCore and PDEStudioCore; plotting goes through PDEStudio (optional).

## Commands

```bash
julia --project -e 'using Pkg; Pkg.test()'                         # full suite (GUI tests need the X display, which the container has)
julia --project=test -e 'using Pkg; Pkg.instantiate()'              # once
julia -t 8 --project=test test/runtests.jl                          # same suite, faster to iterate
HYPERCLOUD_GUI_TESTS=false julia -t 8 --project=test test/runtests.jl   # skip PDEStudio/GLMakie tests
HYPERCLOUD_BACKEND=ka_cpu julia -t 8 --project=test test/runtests.jl    # KernelAbstractions CPU backend (checks kernel rules)
julia --project=docs docs/make.jl                                   # docs (instantiate docs env first)
pipx run --spec aisignoff==0.20.1 aisignoff report --html docs/src/assets/aisignoff.html --with-source  # optional, before make.jl: the AI Signoff Report page (CI does it)
julia -t auto --project=test/gpu test/gpu/runtests.jl                # device checks, AMD GPU only (CASE=<regex>)
julia -t auto --project=test/gpu benchmark/runners.jl                # CPU vs GPU runner benchmark
```

`test/runtests.jl` runs its test groups (`walls-conservative`, `sims-bgk`, `walls`, `sims`, `units`, `examples`,
`sweep-a`, `sweep-b`: files in `test/`, longest first) in parallel child processes with the same julia flags and
environment (CI can run one job per group: keep the groups balanced, and the CI caller's `test-groups` list in step);
`HYPERCLOUD_TEST_GROUP=<group>` runs one group in the current process, `HYPERCLOUD_TEST_JOBS=1` all of them one
after the other. The suite is dominated by compilation (each method is a new type combination of the stepper).

`HYPERCLOUD_BACKEND` accepts `polyester` (default), `threads`, `ka_cpu`. Run the suite
with `ka_cpu` too when a change touches anything that ends up in a kernel.

## Layout

| Path | Contents |
|:-----|:---------|
| `src/PDEs/` | Equations (conservative form), `prim2cons`, `analytical_solution` |
| `src/ICs/` | Initial condition functors and `build_ic` |
| `src/BoundaryConditions/` | Wall operators for HyperCloudCore's `MirrorBC`: `SlipWall` (Euler, BGK specular), `DiffuseWall` (BGK), `slip_wall`/`diffuse_wall` |
| `src/SourceTerms/` | Kinetic relaxation source terms |
| `src/Builder/` | `build_equation`, kinetic system builder, reference solutions |
| `src/SimulationFunctions/` | `run_simulation` (physics from the parameters: BGK equation, `Kinetic` namespace, or direct) and its aliases `run_direct_simulation`, `run_kinetic_simulation`, `run_bgk_simulation` (stored `:sim_func_name`s): one recipe (`_run` in `run.jl`) with hooks per physics and run form |
| `src/device.jl` | Device runs: `storage_for`, `with_backend`, host/device copies, memory limit |
| `src/checkpoint.jl` | Checkpoints for exact restarts (`set_checkpointing!`, `Checkpointing`, JLD2 files keyed by the run hash) |
| `src/inbuilt_methods.jl` | `create_method`, master method dictionary |
| `src/Examples/` | Exported example functions (`euler_1d_sod`, …) used by `@sim`/`@plot` |
| `src/macros.jl` | `@sim`, `@plot`, `@backup`, the settings `set_bonito_server!`, `set_config_paths!` |
| `src/precompile.jl` | PrecompileTools workload: tiny direct, BGK and block-BGK runs (no files, no progress bar, no log) compiled into the package image |

## Configuration model

- A run is one flat `Dict{Symbol, Any}`. Keys are namespaced by prefix (`:PDE_name`,
  `:Grid_Ns`, `:Weight_range`, `:Scheme_order`, `:MOOD_criterion`, …);
  `extract_namespace` strips the prefix before a builder sees it. Unprefixed keys are global
  (`:tmax`, `:snapshots`, `:T`, `:sim_func_name`). `:sim_func_name` names the solver for PDEStudioCore and enters the
  hash: new configurations use `:run_simulation`; never rewrite the alias names in existing configs, method
  dictionaries or `create_method`'s guess (IMEX → `:run_kinetic_simulation`), or every stored hash changes.
- Misspelled keys are silently ignored (e.g. `:Grid_boundary` instead of `:Grid_bc`; `:Grid_bc_map` is an alias). When
  adding or renaming a key, update `docs/src/configuration.md` and add a test that the
  key has an effect.
- Extend by dispatch on `Val(name)`: e.g. a new IC is a functor plus
  `build_ic(::Val{:my_ic}, conf::Dict, ctx::Dict)`; equations the same way via
  `build_equation`. New equations implement the HyperCloudCore API (`flux`,
  `max_eigenvalue(eq, U, d, shift)`, `wave_speed`, `is_admissible`, `cons2prim`, and HyperCloud's `prim2cons`,
  `fluid_velocity` for Lagrangian movers) and should provide `analytical_solution` where
  one exists.
- Parameter dicts are hashed by PDEStudioCore to name cache files: renaming keys or
  changing defaults that end up in the dict changes the hashes of the user's existing
  results. Call that out in the PR.

## Conventions

- Requires Julia 1.12 (`[compat]`).
- Numerics that would work for any equation belong in HyperCloudCore, not here.
- Precision follows `:T`: ICs, equations and builders must keep the requested float type
  (tested for Float32 and Float64).
- Runs must work on the GPU path: setup stays on the host, the grid/scheme/stepper move to
  the device via `context[:Storage]`; no scalar indexing of device arrays in the runners.
- The runners catch exceptions and return `nothing`; tests and scripts must check
  `sim !== nothing` and should look at the log, not only at the return value.
- Every export needs a docstring that appears in the docs (`checkdocs = :exports`).
  Docs cross-link to HyperCloudCore; for a local build set `HYPERCLOUDCORE_INVENTORY` to
  `../HyperCloudCore.jl/docs/build/objects.inv` (github.io may be unreachable here).
- New examples go into `src/Examples/` (exported function + `_main.jl` include) and
  `docs/src/examples.md`; keep their default run time short.
- Commit subjects follow the repo style: `Area: what changed`.
- Every user-visible change gets a line in `CHANGELOG.md` (the full discussion, measurements) and, if a user has
  to act on it or would notice it (breaking change, changed results or hashes, stricter inputs, new API, big speed
  or memory change), a short line in `RELEASE_NOTES.md` under "Unreleased". At a release (the bump PR, on the
  user's request) that section becomes the version's heading. Keep the notes short; link to the changelog.

## Rules for kernel code

The physics hooks (fluxes, moments, sources, walls, their block forms) run inside HyperCloudCore's kernels, so its kernel
rules apply (see its `CLAUDE.md` and `docs/src/gpu_roadmap.md`), and in particular:

- No run-time index into a fixed-size vector that lives in the kernel arguments (the `SVector`s of an equation, a
  face, the species' offsets): on a GPU it copies all arguments of the kernel to local memory. The velocity grid reaches
  the kernels as arrays (`BGKEquation`'s kernel form, HyperCloudCore's `kernel_tables`: read the nodes through
  `velocity_node` / `_velocity_component` / `_grid_axis`, never `eq.nodes[i]`); a short vector's entry goes through a
  chain of selects (`_entry`, `_species_block`); loops over a block's components are unrolled (`_unrolled_fold`).
- `@inline` every closure on a kernel path: `_select(@inline(sp -> …), …)`, `ntuple(@inline(j -> …), Val(W))`, `@inline`
  as the first statement of a `do` block. A closure (or another function) that is not inlined and gets the equation
  gets a pointer into the kernel arguments, with the same copy.

## Orchestration

State lives in files, not in any agent's memory: `.agents/state/` (tasks, decisions,
handoff) and `.agents/runs/` (worker output). Read and change it through the `agents`
MCP server (or the `agents` command), so that any model can take over at any time.

- Start a session as orchestrator with `get_briefing`; end it with `write_handoff`.
- Route work, don't do it: create tasks, `dispatch` them to the aliases in
  `.agents/config.json`, check the runs, review, mark tasks done.
- Record every decision that a later orchestrator must not undo with `add_decision`.
- Your own memory or notes system is a cache. If it disagrees with `.agents/state/`,
  the files win.

<!-- aisignoff:begin -->
## AI signoff

This repository declares AI use with [aisignoff](https://www.industrial-mathematics.org/aisignoff/).
Before you commit or open a pull request, run `aisignoff guide --role dev` and follow it.
If you are reviewing a change instead, run `aisignoff guide --role review`: a reviewer only reviews and changes nothing.
<!-- aisignoff:end -->
