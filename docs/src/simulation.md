# Simulation Engine

[`run_simulation`](@ref) turns a flat parameter dictionary into a complete solver, runs it, and packages the
result. The parameters say what runs:

| Parameters | Run |
|:-----------|:----|
| `:PDE_name => :bgk` or `:bgk_mixture` | the discrete-velocity [BGK model](PDEs/bgk.md) with its collision term ([BGK simulation](@ref)) |
| otherwise, a `Kinetic` namespace (`:Kinetic_velocities`), unless named `:run_direct_simulation` | the kinetic relaxation approximation of the PDE ([Kinetic simulation](@ref)) |
| otherwise | the PDE itself ([Direct simulation](@ref)) |

```julia
params[:sim_func_name] = :run_simulation   # the solver PDEStudioCore looks up (part of the parameter hash)
sim = run_simulation(params)               # `nothing` if anything failed (the error is logged)
```

[`run_direct_simulation`](@ref), [`run_kinetic_simulation`](@ref) and [`run_bgk_simulation`](@ref) are aliases of
`run_simulation`: stored parameter sets (and [`create_method`](@ref), which guesses the name from the stepper) name them
in `:sim_func_name`, which enters the parameter hash, so the names stay. The name does not choose the physics, the
parameters do; a BGK configuration named `:run_kinetic_simulation` runs the BGK model, an IMEX method on an equation
without a `Kinetic` namespace the PDE itself. The one exception keeps what that runner always did: a run named
`run_direct_simulation` (by `:sim_func_name`, or called by that name) ignores the `Kinetic` namespace, so a direct
method merged by hand onto shared parameters with `Kinetic` keys stays the direct run its stored results are
(PDEStudioCore drops those keys anyway for the master method dictionary's explicit methods, `:ignore => ignore_relax`).

## Pipeline

Every run follows the same steps, sharing one `context` dictionary (see
[Builder API](builder.md); the numerical builders are HyperCloudCore's
[config-driven builders](@extref HyperCloudCore Config-Driven-Builders)):

1. **Split the parameters** into namespaces with `extract_namespace` (`PDE`, `Grid`, `Weight`,
   `Flux`, `Limiter`, `MOOD`, `Scheme`, `IC`, `Time`, `Adapt`, and `Kinetic` for the kinetic relaxation).
2. **Build the equation, tableau and initial condition.** The equation determines `D` and the
   size of the initial state. Kinetic and BGK runs then configure the equation and sources used for stepping.
3. **Build the geometry and particle grid**, including the MLS weight function, then configure
   particle adaptivity from the `Adapt` namespace.
4. **Build the spatial discretization:** flux, limiter, MOOD and scheme.
5. **Build the time stepper** from the tableau (explicit RK or IMEX) and the spatial discretization.
   Standard runs use HyperCloudCore's
   [`GeneralRKTimeStepper`](@extref HyperCloudCore HyperCloudCore.GeneralRKTimeStepper).
   Block runs use [`BlockTimeStepper`](@extref HyperCloudCore HyperCloudCore.BlockTimeStepper).
6. **Apply the initial condition.**
7. **Integrate** with [`solve_equation`](@ref) up to `tmax`, using either a fixed `dt` or a CFL
   number.
8. **Package**: `solve_equation` returns the run as an `AbstractSimData` (a PDEStudioCore `LSimData`) with the
   snapshots, the statistics (`Runtime`, `k_step`, particle counts, the per-particle snapshot fields, a free body's
   state) and the run's metadata (versions, backend, steps, whether it stopped early or blew up); see
   [Return value](@ref). The pipeline adds its `:provenance` (PDEStudioCore, Julia and HyperCloud versions, host,
   threads, git commit, wall time). `load_sim_data(params).metadata` returns all of it; PDEStudioCore's
   `sim_data_table()` lists the stored runs.

The simulation precision is `params[:T]` (default `Float64`).

Collisions and conservative walls conserve mass to round-off of the run's precision: a few eps per implicit stage,
which accumulates to roughly 1e-5 relative over a few hundred steps in `Float32` (roughly 1e-13 in `Float64`). The
sign varies from run to run, so this is round-off, not a one-directional leak. These numbers were measured in one
set-up (a periodic 2-D BGK lattice, ARS222, 333 steps); other set-ups differ. Use `Float64` for mass budgets tighter
than that.

The first run of a session compiles its solver. The code every run shares (the builders, the grid and its neighbour
search, the time loop, the snapshots) is compiled into HyperCloud's package image by a precompile workload (a tiny 1-D
linear advection run with Upwind1 and RK2, a 1-D BGK run with ARS222 and MUSCL2, and its block form), so a first run
compiles only what its own equation, scheme and stepper add.

!!! warning "Errors are caught"
    When setup or integration throws an exception, `run_simulation` and its aliases log it with
    a backtrace and return `nothing`. A keyboard interrupt is rethrown. Check the returned value
    when calling a runner directly, for example with `@assert sim !== nothing`.

## Running on a GPU

`run_simulation` places a run where HyperCloudCore's execution backend runs ([`storage_for`](@ref);
see [Execution backends](@extref HyperCloudCore Execution-backends-and-the-GPU-roadmap)).
The CPU backends ([`PolyesterBackend()`](@extref HyperCloudCore HyperCloudCore.PolyesterBackend), the
default, [`ThreadsBackend()`](@extref HyperCloudCore HyperCloudCore.ThreadsBackend) and
`KernelAbstractions.CPU()`) keep the run in host memory. With a GPU backend, the grid, the scheme
and the time stepper live on the device (`context[:Storage]`). No parameter changes, so a GPU run
has the same parameter hash as its CPU counterpart:

```julia
using HyperCloud, AMDGPU          # or CUDA / Metal / oneAPI
set_backend!(ROCBackend())
sim = run_simulation(params)
set_backend!(PolyesterBackend())  # back to the CPU

with_backend(() -> run_simulation(params), ROCBackend())   # the same, scoped
```

- The grid is constructed on the host and then moved to the device; the time steps (neighbour
  search, MOOD, boundary conditions, CFL estimate) run there.
- Initial conditions are evaluated on the host and copied over once; each snapshot copies the
  active particles back. The returned `sim` therefore holds plain host arrays.
- Particle adaptivity works; a step that actually inserts or merges particles copies the grid to the
  host and back.
- All schemes, including `:WENO`, and all grid movers run on the device.
  What still runs on the host is listed under
  [Not yet on the device](@extref HyperCloudCore Not-yet-on-the-device).
- Custom equations, boundary conditions and source terms run inside the time step and must
  follow the [rules for kernel bodies](@extref HyperCloudCore Rules-for-kernel-bodies) (bits types,
  no allocation, no dynamic dispatch). Initial conditions only run on the host.

### Memory limit

By default the buffers of a run grow on demand; growing a buffer briefly holds the old and the new
array at once, which is where a run on a nearly full device fails. `set_memory_limit!(bytes)`
instead sizes every buffer of the following runs once, to the largest particle capacity under the
limit (HyperCloudCore's [`reserve!`](@extref HyperCloudCore HyperCloudCore.reserve!)), and a run that
outgrows it stops with a [`CapacityError`](@extref HyperCloudCore HyperCloudCore.CapacityError):

```julia
set_memory_limit!(12 * 2^30; slots_per_particle = 40)   # 12 GiB; room for neighbourhoods to grow
sim = run_simulation(params)                              # stats: reserved_particles, reserved_bytes
set_memory_limit!(nothing)
```

Like the backend it is a session setting, not a parameter, so it does not change the run hash.
`slots_per_particle` defaults to what the initial neighbour lists need; raise it for moving or adaptive
grids.

!!! warning "Device reservations (AMDGPU 2.9.1, ROCm 7.2)"
    A reservation on a device can zero grid buffers when earlier device runs happened in the same
    Julia session (see HyperCloudCore's [memory budget](@extref HyperCloudCore Memory-budget) notes).
    The runs compare the grid before and after the reservation and refuse to run when it changed.
    Until this is fixed upstream, start reserved GPU runs in a fresh session.

### Checkpoints

A run on a preemptible cluster partition can be killed at any time. With `set_checkpointing!(dir)` every
following run saves its state to `dir/<hash>.jld2` (the hash of its parameters, the name
of its result file) every `every` seconds of wall time, a run that finds its file resumes from it, and the
file is removed when the run is done:

```julia
set_checkpointing!("results/checkpoints"; every = 20 * 60)   # every 20 minutes
sim = run_simulation(params)           # killed, started again with the same parameters: resumes
set_checkpointing!(nothing)
```

- **Exact.** The resumed run ends with the result of a run that went through, bit for bit (on the same
  backend and device model; a GPU of another model may round differently): the state at the end of a
  step is saved with HyperCloudCore's [`checkpoint_state`](@extref HyperCloudCore HyperCloudCore.checkpoint_state)
  (the states, the particle set with its volumes: moving grids, adaptivity, moving pieces and block states
  included), together with the time loop's own state and the snapshots stored so far; everything else is
  rebuilt from the configuration.
- **Safe to kill at any time.** A checkpoint is written to a temporary file and then renamed, so the file is
  always complete; the steps after the last checkpoint are computed again.
- **Records.** The steps and the wall time (`:Runtime`) count all attempts, and `metadata[:restarts]` is the
  number of resumes. A file written with other package versions or another backend is resumed with a
  warning (the run continues, not necessarily bit for bit); an unreadable one is moved aside
  (`.unreadable`) and the run starts from ``t = 0``.
- **Size.** A checkpoint holds the full state (a block state of many velocities is large: about
  ``8 N M`` bytes in `Float64`) and the snapshots stored so far (for the kinetic runs without blocks,
  the full distributions).

Like the memory limit it is a session setting, not a parameter, so it does not change the run hash.
`solve_equation` takes a [`Checkpointing`](@ref) directly (`checkpoint = Checkpointing(path; every)`) for
scripts that drive the time loop themselves.

## Direct simulation

The direct runner evolves the equation in the `PDE` namespace for non-BGK configurations
without `:Kinetic_velocities` or with the solver name `:run_direct_simulation`.

- No source terms are attached.
- The initial condition is evaluated at every particle.
- The stored states are the variables the equation evolves (conservative variables for Euler).

## Kinetic simulation

With a `Kinetic` namespace (`:Kinetic_velocities`) the run replaces the macroscopic system with ``M`` variables by a
linear kinetic system with ``N_K`` variables plus a stiff relaxation term (see
[Kinetic Relaxation](SourceTerms/kinetic.md)).

- **Two equations.** The macroscopic equation is built first; [`build_kinetic_system`](@ref)
  then builds the kinetic `LinearAdvection` system and the [`RelaxationSourceTerm`](@ref) from
  the `Kinetic` namespace.
- **Kinetic context.** The context is switched to the kinetic equation and `M = N_K`, so the
  same schemes run on the kinetic variables. The relaxation term is registered as an implicit
  source, which requires an IMEX stepper (`:IMEXEuler`, `:ARS222`, `:ARS233`, `:PRSSP3`, `:SSP332`).
- **Initialization.** The macroscopic initial condition is mapped to the kinetic equilibrium
  (Maxwellian) at every particle.
- **Output.** Snapshots are summed back to the macroscopic variables with the source term's
  `Kin2Macro` map. Set `:save_relax => true` to keep the raw kinetic variables instead.

## BGK simulation

`:PDE_name => :bgk` (or `:bgk_mixture`) runs the [BGK equation](PDEs/bgk.md) (the gas mixture), whatever the
`:sim_func_name`, so the method dictionaries (which name the solver by the stepper) work unchanged; see
[`run_bgk_simulation`](@ref).

- **Macroscopic initial data.** Use `D + 2` Euler variables for a single gas and `D + 2` number
  moments per species for a mixture. Each particle starts in the discrete Maxwellian of its initial state.
- **Collision term.** IMEX tableaus treat collisions implicitly and explicit tableaus treat them
  explicitly. For a collisionless single gas use `:PDE_tau => Inf`. A mixture is collisionless when
  all collision constants are zero or both `:PDE_epsilon` and `:PDE_kappa` are infinite.
- **Output.** Snapshots hold the single gas's Euler moments or the number moments of each species
  in order. With the standard BGK form, `:save_relax => true` keeps the distributions.

## API

```@docs
run_simulation
run_direct_simulation
run_kinetic_simulation
extract_namespace
storage_for
set_device_selector!
with_backend
set_memory_limit!
get_memory_limit
set_checkpointing!
get_checkpointing
Checkpointing
remove_checkpoint
```
