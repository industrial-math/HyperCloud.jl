# Time Integration

[`solve_equation`](@ref) runs the time loop: it computes the step size, advances the particle
grid with the chosen Runge–Kutta or IMEX stepper (HyperCloudCore's
[Time Stepper](@extref HyperCloudCore Time-Stepper)), applies particle adaptivity between steps if
it is enabled, reports progress, and stores snapshots.

## Time step

- **Fixed:** with `is_cfl = false`, `dt` is the physical time step.
- **CFL:** with `is_cfl = true` (`:Time_CFL` in a configuration), `dt` is a CFL number and the
  physical step is recomputed every iteration as `dt * get_time_step(pg, eq, div_interp)`. This
  uses the current wave speeds of the equation and the MLS derivative stencils of the grid; see
  HyperCloudCore's [CFL time step](@extref HyperCloudCore CFL-time-step) for the formula and
  measured limits, and [Time step of kinetic runs](@ref) for the BGK models (much larger CFL numbers; a run above the
  measured limit gets a warning).

The last step is shortened so the run ends exactly at `tmax`.

If the step collapses (to ``\max(10^{-12}, 4\varepsilon)\,t_{max}`` or less, with the machine epsilon ``\varepsilon`` of the run's float type: ``10^{-12}\,t_{max}`` in `Float64`, about ``5\cdot10^{-7}\,t_{max}`` in `Float32`; relative, so no time scale is assumed) or is not finite (NaN states or unbounded wave speeds after a
blow-up, or an infinite CFL number or fixed step), or a stored intermediate snapshot is not finite, the loop stops
before `tmax` with a warning that gives the time reached; a non-finite final snapshot (at `tmax`) gives a warning
too. Each blow-up is reported once. The snapshot check also catches blow-ups the step doesn't see: fixed time steps,
equations with constant wave speeds (linear advection, BGK, kinetic runs) and CFL estimates that skip NaN
particles. The final slot then holds the state at that time, snapshots that were not reached are dropped
by the runners, and no NaN time is recorded. The runners still return the data, so check the warning or
`t[end]`. A snapshot more than ``10^8`` times larger than the initial state gives a warning (once) without
stopping the run. If no wave moves at all (an infinite CFL step with a finite state), the run advances straight to `tmax`.

## Snapshots

`snapshots + 1` states are stored, at the target times `range(0, tmax, length = snapshots + 1)`;
`snapshots` must be at least 1 (an `ArgumentError` otherwise).

- Snapshot 1 is the initial state at `t = 0`.
- Each further snapshot is taken at the end of the first step that reaches its target time,
  so `t[k]` can lie slightly after the target.
- The final state is always stored in the last slot.

Every snapshot copies positions and states (and the snapshot fields, see below) into new
arrays, so later steps do not modify stored snapshots. With `remove_ghosts = true` only non-boundary particles are kept. The runners
pass `:remove_ghosts` from the configuration (default `true`); `solve_equation` itself defaults
to `false`.

## Progress output

- `show_progress = true`: a progress bar.
- `show_progress = false`: an `@info` line with the percentage and an ETA (HH:MM:SS) every
  `progress_interval` seconds, which is better suited for log files.

The runners take both settings from global switches: `enable_progress_bar!(false)` and
`set_progress_interval!(seconds)`.

The loop also logs the execution backend of the parallel loops (see
[`set_backend!`](@extref HyperCloudCore HyperCloudCore.set_backend!)).

## Return value

`solve_equation` returns the run as a PDEStudioCore `LSimData` (`create_sim_data`), ready to be saved or plotted:

- `sim.x[k]`, `sim.u[k]`, `sim.t[k]`: the stored snapshots. These are the snapshots the run reached, so a run that stopped
  early has fewer than `snapshots + 1`.
- `sim.u[k]` holds `snapshot_state(u)` of every particle's state: the state itself by default, the macroscopic moments
  for the kinetic and BGK runners.
- `sim.params`: the keyword `params`, the run's parameters. They name the dataset's file in PDEStudioCore's pipeline.
- `sim.metadata`: the run's metadata (`run_metadata`: information about the run that is not data and is never
  plotted):
  - `:hypercloudcore` (the HyperCloudCore version), `:backend` and `:float_type`;
  - `:steps` and `:t_final` (the time reached);
  - `:stopped_early` (`true` if the run stopped before `tmax`, e.g. after a blow-up) and `:finite` (`false` if the last
    stored state is not finite: a blow-up the time step does not see, with a fixed `dt` or constant wave speeds, is
    only detected at stored snapshots and can reach `tmax`). A blown-up run is cached like any other, so check both
    flags before using it;
  - `:restarts` with a checkpoint;
  - `:bodies` with a free body: its trajectory per time step (see [Free bodies](@ref)).
- `sim.stats`: the statistics of the run, each registered with the dimensions it keeps:

| statistic | kept | value |
|:----------|:-----|:------|
| `:Runtime` | `Symbol[]` (a number) | wall-clock time of the loop in seconds (all attempts of a resumed run) |
| `:k_step` | `Symbol[]` | time steps taken (all attempts) |
| `:final_particle_count` | `Symbol[]` | particles of the grid at the end, ghosts included |
| `:particle_count` | `:time` | particles stored in each snapshot |
| each of `snapshot_fields` | `:all` | that per-particle array of the grid at each snapshot, aligned with `sim.x[k]` |
| `:body_x`, `:body_angle`, `:body_force`, … | `:time` | with a free body: its state at each snapshot ([`HyperCloud.BODY_STATISTICS`](@ref)) |
| `:reserved_particles`, `:reserved_bytes` | `:none` | with a [memory limit](@ref "Memory limit"): the reservation |

`snapshot_fields` (keyword, default [`DEFAULT_SNAPSHOT_FIELDS`](@ref) `= (:volumes, :particle_orders)`) names the
per-particle arrays of the grid stored with every snapshot: `:volumes`, `:particle_orders`, `:neighbor_counts`,
`:is_boundary`, `:tags`, `:wall_distances`. A method of [`snapshot_field`](@ref) for another name adds a field.

- The fields are copied with the positions (on a device: host copies). With `remove_ghosts` they are copied for the same
  particles.
- A checkpoint stores them with the snapshots, so a resumed run returns them complete.
- More statistics can be added to the returned dataset with PDEStudioCore's `add_stat!`.

PDEStudioCore stores a statistic with the dataset's component count and float type: a per-particle field holds `M` copies
of each value. The runners therefore store no fields for the full kinetic states (`:save_relax`) unless
`:snapshot_fields` is given.

### MOOD diagnostics

With `:MOOD_diagnostics => true` the stepper records what MOOD rejects and why
(the section on diagnostics of [MOOD](@extref HyperCloudCore Multi-Dimensional-Optimal-Order-Detection-(MOOD)) in HyperCloudCore), and every
snapshot stores the record of the steps since the previous one as per-particle fields, [`MOOD_DIAGNOSTIC_FIELDS`](@ref HyperCloud.MOOD_DIAGNOSTIC_FIELDS):

| field | meaning |
|:--|:--|
| `mood_steps` | steps in the interval (the same for every particle) |
| `mood_rejections`, `mood_reasons` | rejected candidates and the OR of their reason bits (`mood_reason_names(Int(x))`: `:dmp`, `:near_jump`, `:rough`, `:smooth`, `:no_tolerance`, `:extremum_sign`, `:extremum_ratio`, `:transport`, `:relaxation`, `:inadmissible`, …) |
| `mood_component`, `mood_violation`, `mood_range`, `mood_scale`, `mood_tolerance`, `mood_relative_violation` | the worst rejection: its component (through the blocks of a block state), the violation, the range over the stencil, the scale, the tolerance applied, violation / range |
| `mood_transport` | the violation of that component without the implicit increment of the stage (IMEX; 0: the relaxation made the violation; `NaN`: no implicit part) |
| `mood_drops`, `mood_floor_rejections` | order decrements, rejections at order 1 |
| `mood_dropped_steps`, `mood_lowered_steps`, `mood_lowered_edges` | steps below the order of the scheme, steps with an edge below it, the summed share of such edges (`EPD2` lowers edges two hops from a drop, which `particle_orders` does not show) |

```julia
sim   = run_simulation(merge(params, Dict{Symbol, Any}(:MOOD_diagnostics => true)))
k     = length(sim.t)
share = [d[1] / s[1] for (d, s) in zip(sim.stats[:mood_lowered_steps][k], sim.stats[:mood_steps][k])]   # of the last interval
why   = mood_reason_names(reduce(|, Int(r[1]) for r in sim.stats[:mood_reasons][k]))
sim.metadata[:mood_diagnostics][:component_rejections][k]                                              # per component
```

- The run is the same bit for bit; it is stored as another dataset (the key is a parameter).
- `:snapshot_fields` may pick some of the fields (`(:volumes, :mood_drops, :mood_reasons)`); otherwise all are stored.
- A method without MOOD (`:MOOD_criterion => :none`: unlimited, a limiter) records nothing: its run stores none of the
  fields, also the picked ones, and says so in an `@info` line. The methods of a sweep can therefore share
  `:MOOD_diagnostics => true`. Naming a diagnostic field in `:snapshot_fields` without the key is an error.
- The record is per particle index: with adaptivity or reordering between the steps a particle's record is not that of
  one fluid element. A resumed run starts its record at the resume.
- Not available on a state split over devices (`:PDE_devices`).

## API

```@docs
solve_equation
snapshot_field
DEFAULT_SNAPSHOT_FIELDS
HyperCloud.MOOD_DIAGNOSTIC_FIELDS
```
