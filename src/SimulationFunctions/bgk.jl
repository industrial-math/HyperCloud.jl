
export run_bgk_simulation

"""
    run_bgk_simulation(params::ParamDict) -> Union{AbstractSimData, Nothing}

An alias of [`run_simulation`](@ref), kept for the parameter sets that name it in `:sim_func_name` (the name is part of
their hash): it runs what the parameters describe. The BGK run, the physics of parameters with `:PDE_name => :bgk`
or `:bgk_mixture` whatever their `:sim_func_name`, is the discrete-velocity BGK model (`:PDE_name => :bgk`, see
[`BGKEquation`](@ref)) or a gas mixture (`:PDE_name => :bgk_mixture`, [`BGKMixture`](@ref)). The particle
state is the distribution at the velocity nodes; the `IC` namespace gives the macroscopic state
`(ρ, ρu..., E)` (initial conditions are built with `M = D + 2`, like an Euler run with the same `γ`; for a
mixture the species' number moments `(n_s, n_s u_s..., e_s)`, `M = L (D + 2)`, see [`mixture_state`](@ref)), and
every particle starts in its discrete Maxwellian. The collision term is implicit for an IMEX tableau
([`BGKRelaxation`](@ref)), explicit for an explicit one ([`ExplicitBGKRelaxation`](@ref)) and dropped in
the collisionless limit (`:PDE_tau => Inf`). Schemes, fluxes, limiters, MOOD and the grid are configured
exactly as for the other equations.

The returned snapshots hold the macroscopic moments `(ρ, ρu..., E)`, directly comparable with Euler
runs (for a mixture the species' number moments, see [`species_primitives`](@ref)); with `:save_relax => true` they keep the
full distributions instead.
"""
run_bgk_simulation(params::ParamDict)::Union{AbstractSimData, Nothing} = run_simulation(params)

"The BGK run (`run_simulation` with `:PDE_name => :bgk` or `:bgk_mixture`): the discrete-velocity models with their collision term, standard or in blocks."
struct _BGK <: _Physics end
_banner(::_BGK) = "BGK Simulation"
_label(::_BGK) = "BGK"

function _setup!(context::Dict, ::_BGK, eq, conf, params::ParamDict)
    eq isa DiscreteVelocityEquation ||
        error("the BGK run needs a BGK equation (:PDE_name => :bgk or :bgk_mixture), got $(typeof(eq))")
    W = _block_width(conf.PDE)
    W == 0 && _refuse_block_keys(conf.PDE)
    W > 0 && _save_relax(params) && error("the block form stores the macroscopic moments only (:save_relax is not available)")
    stepped = W == 0 ? eq : _block_form(eq, W)

    # the initial condition lives in the macroscopic variables (Euler's; the species' number moments of a mixture)
    _set_equation!(context, _ic_equation(eq), _ic_length(eq))
    IC = build_ic(conf.IC, context)
    _set_equation!(context, stepped)

    # the collision term: implicit for IMEX tableaus, explicit otherwise
    if W == 0
        sources = bgk_sources(eq, context[:Tableau])
        _set_sources!(context, sources)
        @info "$(_describe(eq)), collision: $(_collision_label(sources))"
        return _BGKRun(eq), IC
    end
    # a split state builds the grid and the scheme of the setup on the host (every part copies the grid to its device and
    # builds its own scheme there): built on the device storage they stayed on the default device for the whole run
    devices = _block_devices(conf.PDE)
    device_storage = context[:Storage]
    devices === nothing || (context[:Storage] = Array)
    sources = bgk_sources(stepped, context[:Tableau]; storage = storage_type(context))
    @info "$(_describe(eq)), block form: $(HyperCloudCore.num_blocks(stepped)) blocks of $W, collision: $(_collision_label(sources))"
    run = devices === nothing ? _BlockRun(eq, stepped, sources) : _DeviceRun(eq, stepped, devices, device_storage)
    return run, IC
end

_collision_label((explicit, implicit)) = isempty(explicit) && isempty(implicit) ? "none (collisionless)" :
                                         isempty(implicit) ? "explicit" : "implicit"
# The block stepper takes a single tuple. Each source carries its own implicit or explicit type.
_flat((explicit, implicit)) = (explicit..., implicit...)

"""
    The BGK run with `:PDE_block_width => W`

The BGK model or the mixture on HyperCloudCore's block pipeline ([`BGKBlocks`](@ref), [`BGKBlockRelaxation`](@ref);
[`MixtureBlocks`](@ref), [`MixtureBlockRelaxation`](@ref)): the state of `W` components per particle and block,
`M / W` blocks (`W` must divide the state length of every species), the collision in two passes. Every particle starts in the
discrete Maxwellian of the `IC` state, and the snapshots hold the macroscopic moments (`:save_relax` is refused:
the full distribution is never assembled). `:PDE_devices => n` (or a vector of device ids) splits the blocks over the
devices of one node (HyperCloudCore's `BlockDevices`, see `_DeviceRun`; register the backend's device selector first
with `set_device_selector!`; `Array` storage uses host parts). Split runs support pairwise conservative diffuse walls
with full accommodation and prescribed static faces. Split runs exclude particle adaptivity, memory limits and active
MOOD diagnostics. Split runs support moving boundary pieces and free bodies with
HyperCloudCore 0.11.2 or later. The admissibility check across blocks requires positive density and temperature from
the summed moments. Moving grids run in the ALE frame
with the mean velocity of the moments as the particle velocity (the Lagrangian movers; no conservative Lagrangian
frame on blocks), the kinetic walls (`SlipWall`, `DiffuseWall`) act in two passes (the specular reflection as the exact
node flip where it applies, the reflection off the node grid otherwise). Moving boundary pieces
are swept with every block remapped and particle adaptivity acts on every block (host grids). Storage and the other keys
follow the standard form.
"""
struct _BlockRun{E, B, S}
    eq::E           # the point form (the walls are checked against it)
    bk::B           # the block form
    sources::S      # the block sources `(explicit, implicit)`, see `bgk_sources`
end

# The block form split over devices (`:PDE_devices`, HyperCloudCore's `BlockDevices`): a part per device with a copy of
# the cloud, its own stepper, sources and state over its block range; the snapshots reduce the moments on every part
# and sum them on the host
struct _DeviceRun{E, B}
    eq::E
    bk::B
    devices::Vector{Int}
    storage::Type   # the parts' storage (the setup before the split is built on the host)
end

const _BlockForm = Union{_BlockRun, _DeviceRun}

_finished(run::_BlockRun)  = "BGK Simulation (block form, D=$(get_D(run.eq)))"
# An explicit single device can still run the whole state with one BlockTimeStepper.
function _whole_device_run(run::_DeviceRun, context)
    activate = _device_activator(only(run.devices), run.storage)
    activate === nothing || activate()
    context[:Storage] = run.storage
    sources = bgk_sources(run.bk, context[:Tableau]; storage = run.storage)
    return _BlockRun(run.eq, run.bk, sources)
end

_finished(run::_DeviceRun) = "BGK Simulation (block form on $(length(run.devices)) device part(s), D=$(get_D(run.eq)))"
_scheme_conf(::_BlockForm, params::ParamDict) = _block_scheme_conf(params)
# (the host grid of a split state on a device storage is built on a CPU backend, as `build_run_grid` builds any device
# grid: the run's backend is the device's, which refuses the host arrays)
_build_grid(run::_DeviceRun, grid_conf::Dict, context::Dict) =
    run.storage !== Array ? with_backend(() -> build_run_grid(grid_conf, context), PolyesterBackend()) : build_run_grid(grid_conf, context)

function _build_stepper!(context::Dict, run::_BlockRun, conf, params::ParamDict, pg, IC, adaptivity)
    bk = run.bk
    # (HyperCloudCore's builder takes the options of the standard stepper; a memory limit reserves the block stepper and
    # the block state below)
    method = build_block_timestepper(context, _flat(run.sources); time_conf = conf.Time, blocks_per_launch = _blocks_per_launch(conf.PDE))
    _exact_sizes!(pg, adaptivity, context[:Scheme])
    bs = BlockState(bk, pg; storage = context[:Storage])
    if haskey(context, :MemoryLimit)
        _prepare_patch_load_budget!(bk, pg, params)
        rkw = (; limit = context[:MemoryLimit]::Integer)
        haskey(context, :MemoryTolerance)  && (rkw = (; rkw..., tolerance = context[:MemoryTolerance]::Real))
        haskey(context, :SlotsPerParticle) && (rkw = (; rkw..., slots_per_particle = context[:SlotsPerParticle]::Real))
        context[:Memory] = reserve!(pg, method, bs, context[:Scheme]; rkw...)
    end
    set_initial_conditions!(bs, bk, pg, IC)
    return (method, bs)
end

# A run on a static grid without particle adaptivity cannot grow its buffers: they are sized exactly (HyperCloudCore's
# `_exact_sizes!`). Mark the scheme here since the first CFL can size its caches before the first step.
_exact_sizes!(pg, adaptivity, objs...) =
    (adaptivity === nothing && !HyperCloudCore._is_moving(pg)) && HyperCloudCore._exact_sizes!(pg, objs...)

function _solve(run::_BlockRun, (method, bs), pg, adaptivity, tmax, dt; params::ParamDict, kwargs...)
    bk = run.bk
    flow = _build_open_flow(params, pg, (method, bs), adaptivity)
    # Use the stepper's velocity tables on an open-flow device run, including for its snapshots.
    snapshot_eq = flow === nothing ? bk : method.kernel_pde
    return solve_equation(method, bk, pg, bs, tmax, dt;
                          reduce = @inline((Y, N, nb, i) -> block_moments(snapshot_eq, Y, N, nb, i)),
                          adaptivity = adaptivity, snapshot_fields = _snapshot_fields(params), params = params, open_flow = flow, kwargs...)
end

function _build_stepper!(context::Dict, run::_DeviceRun, conf, params::ParamDict, pg_host, IC, adaptivity)
    bk, devices, storage = run.bk, run.devices, run.storage
    adaptivity === nothing || error("the particle adaptivity is not available on a state split over devices")
    conservative = context[:Flux] isa HyperCloudCore.WallFaces
    conservative && length(devices) > 1 && HyperCloudCore._check_split_wall_faces(context[:Flux])
    haskey(context, :MemoryLimit) && error("a memory limit is not available on a state split over devices yet (set_memory_limit!(nothing))")
    nb = HyperCloudCore.num_blocks(bk)
    length(devices) <= nb || error(":PDE_devices names $(length(devices)) devices for $nb blocks")
    ranges = _device_ranges(nb, length(devices))
    bpl = _blocks_per_launch(conf.PDE)
    scheme_conf = _scheme_conf(run, params)
    HyperCloudCore._validate_split_options(context[:MOOD]; wall_faces = false)
    context[:Storage] = storage
    parts = map(zip(devices, ranges)) do (dev, r)
        activate = _device_activator(dev, storage)
        activate === nothing || activate()
        part = copy(context)                       # (every part its own grid and scheme)
        pg_d = storage === Array ? deepcopy(pg_host) : HyperCloudCore.device_grid(storage, pg_host)
        part[:Grid] = pg_d
        # a scheme per part, built on its device: the scheme's caches (the MLS and slot weights) are device arrays, and
        # the one built before the split lives on the default device (every other part's kernels read it there)
        conservative && (part[:Flux] = _run_flux(conf.Flux, part; first_block = first(r)))
        part[:Scheme] = build_scheme(scheme_conf, part)
        sources = bgk_sources(bk, context[:Tableau]; storage = storage)
        ts = build_block_timestepper(part, _flat(sources); time_conf = conf.Time, blocks_per_launch = bpl, blocks = r)
        _exact_sizes!(pg_d, adaptivity, part[:Scheme])
        bs = BlockState(bk, pg_d; storage = storage, blocks = r)
        set_initial_conditions!(bs, bk, pg_d, IC)
        BlockPart(pg_d, ts, bs; activate = activate)
    end
    @info "$(length(devices)) part(s) on the devices $devices: the blocks $(join(string.(ranges), ", "))"
    return BlockDevices(bk, parts)
end

function _solve(run::_DeviceRun, devs, pg, adaptivity, tmax, dt; params::ParamDict, kwargs...)
    bk = run.bk
    flow = _build_open_flow(params, pg, devs, adaptivity)
    sim = solve_equation(devs, bk, tmax, dt; reduce_partial = (U, b) -> block_moments(bk, U, b),
                         snapshot_fields = _snapshot_fields(params), params = params, open_flow = flow, kwargs...)
    # Diagnostics leave the first part current for snapshots. Preserve the runner's device-selector convention.
    flow === nothing || HyperCloudCore._activate(last(devs.parts))
    return sim
end

_block_form(eq::BGKEquation, W::Int) = BGKBlocks(eq, Val(W))
_block_form(eq::BGKMixture, W::Int) = MixtureBlocks(eq, Val(W))

# The scheme namespace of the block form: MUSCL streams its divergence (`:Scheme_streamed`, HyperCloudCore's `streamed`)
# unless the configuration says otherwise. The buffered divergence keeps a flux difference per neighbour slot for every
# block of a launch, which dominated the memory of a block state (the 2-D orifice: 4.6 GB against 2.8 GB streamed, a
# periodic wave 3.1 GB against 0.6 GB), and the streamed pass was 16–23 % faster on V100 and A30 GPUs. The same scheme
# up to round-off; the default is applied here, not written into the parameters (the run's hash is unchanged).
function _block_scheme_conf(params::ParamDict)
    conf = extract_namespace(params, :Scheme)
    haskey(conf, :streamed) || (conf[:streamed] = true)
    return conf
end

# `:PDE_blocks_per_launch`: the blocks one launch of the passes with per-particle scratch covers (HyperCloudCore's
# `blocks_per_launch`; HyperCloudCore resolves `:auto`; 0 runs all blocks at once)
function _blocks_per_launch(pde_conf::Dict)
    n = get(pde_conf, :blocks_per_launch, :auto)
    n === :auto && return :auto
    (n isa Integer && n >= 0) ||
        throw(ArgumentError(":PDE_blocks_per_launch must be :auto, 0 (all blocks in one launch) or a positive integer, got $(repr(n))"))
    return Int(n)
end

# The equation the initial conditions of a BGK run are built for (`_ic_length` in reference.jl), and the log line of the run
_ic_equation(eq::BGKEquation) = euler_limit(eq)
_ic_equation(eq::BGKMixture) = eq
_describe(eq::BGKEquation) = "BGK: D = $(get_D(eq)), $(num_velocities(eq)) velocities, $(get_M(eq)) equations, " *
                             "γ = $(round(eq.gamma; digits = 4))"
_describe(eq::BGKMixture) = "BGK mixture: D = $(get_D(eq)), $(num_species(eq)) species, $(num_velocities(eq)) velocities, " *
                            "$(get_M(eq)) equations, ε = $(eq.epsilon), κ = $(eq.kappa)"

# Mixture runs: the statistic `:collisions_skipped` (per snapshot, the stored particles whose collision is skipped, see
# `_collision_skipped`) and one warning at the end when it is not zero. Other runs: nothing.
function _collision_statistics!(sim, run::Union{_BGKRun{<:BGKMixture}, _BlockRun{<:BGKMixture}, _DeviceRun{<:BGKMixture}})
    counts = _skipped_counts(run.eq, sim.u)
    add_stat!(sim, :collisions_skipped, counts, :time)
    peak, k = findmax(counts)
    peak > 0 && @warn "mixture collisions skipped: at $peak of $(length(sim.u[k])) stored particles at t = $(sim.t[k]) (the largest " *
                      "count over the snapshots; counts per snapshot in the statistic :collisions_skipped) the collision term is " *
                      "switched off because the state is not physical or a species-pair Maxwellian cannot be represented on the " *
                      "velocity grids; enlarge `vmax` or refine the grid of the species concerned"
    return sim
end
