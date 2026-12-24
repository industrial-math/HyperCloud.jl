# A static planar velocity inlet / pressure outlet for the single-gas block run. The indexed fits are built
# on the host at setup and restore. An update reads the union of their donors and writes only the selected ghosts.
const _OpenFlowRow{T} = Tuple{Vector{Int}, Vector{T}, T}

function _open_number(::Type{T}, x, name) where {T}
    x isa Real && !(x isa Bool) || throw(ArgumentError("open-flow $name must be numeric"))
    return T(x)
end

function _open_flow_options(params, ::Type{T}) where {T}
    c = _open_flow_options_dict(params[:Boundary_open_flow], (:interval, :yspan, :temperature, :inlet, :outlet),
                               (:sections, :section_samples, :probes, :force_tag, :reference_pressure, :stop))
    ci = _open_flow_options_dict(c.inlet, (:tag, :x, :velocity))
    co = _open_flow_options_dict(c.outlet, (:tag, :x, :density))
    interval = _open_number(T, c.interval, :interval)
    temperature = _open_number(T, c.temperature, :temperature)
    density = _open_number(T, co.density, :density)
    all(x -> isfinite(x) && x > 0, (interval, temperature, density)) ||
        throw(ArgumentError("open-flow interval, temperature and outlet density must be finite and positive"))
    c.yspan isa Union{Tuple, AbstractVector} && length(c.yspan) == 2 ||
        throw(ArgumentError("open-flow yspan requires exactly two endpoints"))
    ylo, yhi = map(y -> _open_number(T, y, :yspan), c.yspan)
    isfinite(ylo) && isfinite(yhi) && yhi > ylo ||
        throw(ArgumentError("open-flow yspan must be an increasing finite interval"))
    velocity = ci.velocity isa Real ? _open_number(T, ci.velocity, :velocity) :
               Space{2, T}(map(v -> _open_number(T, v, :velocity), ci.velocity))
    inlet = (; tag = _open_number(Int, ci.tag, :tag), x = _open_number(T, ci.x, :x), velocity)
    outlet = (; tag = _open_number(Int, co.tag, :tag), x = _open_number(T, co.x, :x), density)
    inlet.tag != outlet.tag && isfinite(inlet.x) && isfinite(outlet.x) && inlet.x < outlet.x ||
        throw(ArgumentError("open flow needs distinct tags and increasing, finite donor x coordinates"))
    sections = T[_open_number(T, x, :sections) for x in get(c, :sections, ())]
    samples = get(c, :section_samples, 81)
    samples isa Integer && !(samples isa Bool) && samples >= 1 ||
        throw(ArgumentError("open-flow section_samples must be a positive integer"))
    probes = Space{2, T}[Space{2, T}(map(v -> _open_number(T, v, :probes), x)) for x in get(c, :probes, ())]
    force_tag = get(c, :force_tag, nothing)
    force_tag = force_tag === nothing ? nothing : _open_number(Int, force_tag, :force_tag)
    pressure_ref = _open_number(T, get(c, :reference_pressure, 0), :reference_pressure)
    all(isfinite, sections) && all(x -> all(isfinite, x), probes) && isfinite(pressure_ref) ||
        throw(ArgumentError("open-flow sections, pressure probes and reference pressure must be finite"))
    stop = get(c, :stop, nothing)
    if stop !== nothing
        stop = _open_flow_options_dict(stop, (:rtol, :mean_velocity, :velocity_rtol))
        stop = (; rtol = _open_number(T, stop.rtol, :rtol),
                  mean_velocity = _open_number(T, stop.mean_velocity, :mean_velocity),
                  velocity_rtol = _open_number(T, stop.velocity_rtol, :velocity_rtol))
        force_tag !== nothing && length(probes) >= 2 && !isempty(sections) ||
            throw(ArgumentError("open-flow stopping needs a force tag, two pressure probes and an upstream section"))
        all(isfinite, values(stop)) && stop.rtol > 0 && stop.velocity_rtol > 0 && !iszero(stop.mean_velocity) ||
            throw(ArgumentError("open-flow stopping needs positive tolerances and a finite nonzero mean_velocity"))
    end
    return (; interval, temperature, ylo, yhi, inlet, outlet, sections, samples, probes, force_tag, pressure_ref, stop)
end

function _open_flow_options_dict(c, required, optional = ())
    c isa Dict{Symbol} && all(k -> haskey(c, k), required) && all(k -> k in required || k in optional, keys(c)) ||
        throw(ArgumentError("open-flow options require $required and accept optional keys $optional"))
    return (; c...)
end

function _open_inlet_velocity(v::Real, y::T, lo::T, hi::T) where {T}
    z = clamp((y - lo) / (hi - lo), zero(T), one(T))
    return Space{2, T}(4 * T(v) * z * (1 - z), zero(T))
end
_open_inlet_velocity(v, y::T, lo, hi) where {T} = Space{2, T}(v)

function _open_force_rows(shape::PolylineShape{T}, tag, pos, isb, tags, normals, bins, lo, hi, r) where {T}
    core = HyperCloudCore
    skip = [!isb[i] || tags[i] != tag for i in eachindex(isb)]
    ghosts = core._bin_points(pos, skip, length(pos), lo, hi, r, bins.L, bins.invL)
    rows = _OpenFlowRow{T}[]
    areas = Space{2, T}[]
    for k in findall(==(tag), shape.tags)
        a, b = shape.vertices[shape.segments[k][1]], shape.vertices[shape.segments[k][2]]
        x, n = (a + b) / 2, shape.snormal[k]
        g = core._fit_row(ghosts, pos, x, r, i -> core._align_weight(dot(normals[i], n)))
        β = g === nothing ? zero(T) : min(one(T), last(g) / core._fit_weight(r * r / 4, r * r, T))
        f = β < one(T) ? core._fit_row(bins, pos, x, r) : nothing
        if g === nothing && f === nothing
            throw(ArgumentError("open-flow force tag $tag facet $k has no aligned ghost or interior support"))
        elseif f === nothing
            row = g
        elseif g === nothing
            row = f
        else
            row = (vcat(g[1], f[1]), vcat(β .* g[2], (1 - β) .* f[2]), zero(T))
        end
        push!(rows, row)
        push!(areas, norm(b - a) * n)
    end
    isempty(rows) && throw(ArgumentError("open-flow force tag $tag has no supported facets"))
    return rows, areas
end
_open_force_rows(shape, args...) = throw(ArgumentError("open-flow force_tag requires a PolylineShape domain"))

# A CSR fit row uses indices into the union of donors, shared across every kind of output.
function _open_pack_rows(rows, ::Type{T}) where {T}
    indices, donors, offsets = Int[], Int[], Int[1]
    weights = T[]
    lookup = Dict{Int, Int}()
    for (idx, ws, _) in rows
        for p in idx
            push!(indices, get!(lookup, p) do
                push!(donors, p)
                length(donors)
            end)
        end
        append!(weights, ws)
        push!(offsets, length(indices) + 1)
    end
    return (; donors, fit = (; offsets, indices, weights))
end

function _open_flow_plan(c, pg::ParticleGrid{2, W, T}) where {W, T}
    core = HyperCloudCore
    N, r = pg.meta.N, T(pg.meta.R)
    pos, isb, tags = map(a -> host_view(a, N), (pg.core.positions, pg.core.is_boundary, pg.core.tags))
    box(op) = Space{2, T}(op(x -> x[1], pos), op(x -> x[2], pos))
    lo, hi = box(minimum), box(maximum)
    bins = core._bin_points(pos, isb, N, lo, hi, r, pg.domain.L_wrap, pg.domain.invL_wrap)
    function add_row!(rows, x)
        row = core._fit_row(bins, pos, x, r)
        row === nothing && throw(ArgumentError("open-flow donor stencil at $x has no interior particles"))
        push!(rows, row)
    end
    rows = _OpenFlowRow{T}[]
    ghosts = Int[]
    velocities = Space{2, T}[]
    inlet_count = 0
    for side in (c.inlet, c.outlet)
        get(pg.geometry.bc_map, side.tag, nothing) isa FixedDirichlet ||
            throw(ArgumentError("open-flow tag $(side.tag) requires FixedDirichlet()"))
        previous = length(ghosts)
        for i in eachindex(isb)
            isb[i] && tags[i] == side.tag || continue
            y = pos[i][2]
            add_row!(rows, Space{2, T}(side.x, clamp(y, c.ylo, c.yhi)))
            push!(ghosts, i)
            side === c.inlet && push!(velocities, _open_inlet_velocity(c.inlet.velocity, y, c.ylo, c.yhi))
        end
        length(ghosts) > previous || throw(ArgumentError("no open-flow ghosts carry tag $(side.tag)"))
        side === c.inlet && (inlet_count = length(ghosts))
    end
    all(v -> all(isfinite, v), velocities) || throw(ArgumentError("open-flow inlet velocity must be finite"))
    # Trapezoid rows per section: both span ends (weight dy / 2), the interior samples (dy), then the centre.
    dy = (c.yhi - c.ylo) / (c.samples + 1)
    for x in c.sections
        for k in 0:(c.samples + 1)
            add_row!(rows, Space{2, T}(x, c.ylo + dy * k))
        end
        add_row!(rows, Space{2, T}(x, (c.ylo + c.yhi) / 2))
    end
    probe_offset = length(rows)
    for x in c.probes
        add_row!(rows, x)
    end
    force_offset = length(rows)
    areas = Space{2, T}[]
    if c.force_tag !== nothing
        wall = get(pg.geometry.bc_map, c.force_tag, nothing)
        if wall isa MirrorBC && wall.op isa DiffuseWall && wall.op.conservative
            throw(ArgumentError("open-flow force_tag needs a ghost-state wall for its traction fit"))
        end
        force_rows, areas = _open_force_rows(pg.geometry.shape, c.force_tag, pos, isb, tags,
                                             host_view(pg.core.normals, N), bins, lo, hi, r)
        append!(rows, force_rows)
    end
    packed = _open_pack_rows(rows, T)
    return (; packed..., ghosts, velocities, inlet_count, dy, probe_offset, force_offset, areas)
end

function _open_flow_part(plan, c, method, bs::BlockState{W, T}) where {W, T}
    AT = typeof(parent(bs.data)).name.wrapper
    fit = map(AT, plan.fit)
    Q = isempty(plan.areas) ? SVector{4, T} : SVector{7, T}
    return (; bs, bk = method.kernel_pde, fit, donors = AT(plan.donors), ghosts = AT(plan.ghosts),
            velocities = AT(plan.velocities), moments = AT(Vector{Q}(undef, length(plan.donors))),
            alpha = AT(Vector{SVector{4, T}}(undef, length(plan.ghosts))),
            valid = AT(Vector{Bool}(undef, length(plan.ghosts))),
            sections = AT(Vector{SVector{8, T}}(undef, length(c.sections))),
            probes = AT(Vector{T}(undef, length(c.probes))),
            forces = AT(Vector{Space{2, T}}(undef, length(plan.areas))), areas = AT(plan.areas))
end

# The schedule and reported history are checkpointed. Everything else is immutable geometry or scratch.
mutable struct _OpenFlow{C, P, A, M}
    config::C
    plan::P
    parts::A
    combined::M
    history::Vector{NamedTuple}
    converged::Bool
end
function _build_open_flow(params, pg::ParticleGrid{D, W, T}, stepper, adaptivity) where {D, W, T}
    haskey(params, :Boundary_open_flow) || return nothing
    isdefined(HyperCloudCore, :_fit_row) ||
        throw(ArgumentError(":Boundary_open_flow needs HyperCloudCore's static fit rows"))
    adaptivity === nothing && !HyperCloudCore._is_moving(pg) ||
        throw(ArgumentError(":Boundary_open_flow requires a static grid without particle adaptivity"))
    c = _open_flow_options(params, T)
    plan, parts, combined = _open_flow_storage(c, pg, stepper)
    return _OpenFlow(c, plan, parts, combined, NamedTuple[], false)
end

function _open_flow_storage(c, pg, (method, bs)::Tuple)
    p = _open_flow_plan(c, pg)
    return _open_plan_metadata(p), (_open_flow_part(p, c, method, bs),), nothing
end

function _open_flow_storage(c, pg, devs::BlockDevices)
    p = _open_flow_plan(c, pg)
    parts = map(devs.parts) do pt
        pt.activate === nothing || pt.activate()
        _open_flow_part(p, c, pt.ts, pt.bs)
    end
    combined = length(parts) == 1 ? nothing : Vector{eltype(first(parts).moments)}(undef, length(p.donors))
    return _open_plan_metadata(p), parts, combined
end

_open_plan_metadata(p) = (; p.inlet_count, p.dy, p.probe_offset, p.force_offset,
                           donor_count = length(p.donors), ghost_count = length(p.ghosts))

# The macroscopic moments (and, with a force query, the three independent in-plane stresses) of a donor.
@inline _open_moments(u, bk, Y, N, nb, off, p, ::Type{<:SVector{4}}) = u
@inline function _open_moments(u, bk, Y, N, nb, off, p, ::Type{<:SVector{7}})
    s = HyperCloudCore._sum_blocks(HyperCloudCore.block_stress_moments, (bk,), Y, N, nb, off, p)
    return SVector(u[1], u[2], u[3], u[4], s[4], s[5], s[6])
end
@inline function _open_donor!(i, out, ids, bk, Y, N, nb, off)
    @inbounds p = ids[i]
    u = HyperCloudCore._sum_blocks(block_moments, (bk,), Y, N, nb, off, p)
    @inbounds out[i] = _open_moments(u, bk, Y, N, nb, off, p, eltype(out))
    return nothing
end

@inline function _open_at(f::F, row, fit, values, init) where {F}
    s = init
    @inbounds for k in fit.offsets[row]:(fit.offsets[row + 1] - 1)
        s += fit.weights[k] * f(values[fit.indices[k]])
    end
    return s
end

@inline _open_U(u) = SVector(u[1], u[2], u[3], u[4])
@inline _open_positive(x) = isfinite(x) && x > zero(x)
@inline function _open_pressure(u::SVector{K, T}, γ) where {K, T}
    _open_positive(u[1]) || return T(NaN)
    p = (γ - one(T)) * (u[4] - T(0.5) * (u[2]^2 + u[3]^2) / u[1])
    return _open_positive(p) ? p : T(NaN)
end

@inline function _open_alpha!(i, alpha, valid, fit, values, velocities, count, rho_out, θ, bk)
    T = typeof(θ)
    u = _open_at(_open_U, i, fit, values, zero(SVector{4, T}))
    if !_open_positive(u[1])
        @inbounds valid[i] = false
        return nothing
    end
    @inbounds v = i <= count ? velocities[i] : Space{2, T}(u[2], u[3]) / u[1]
    ρ = i <= count ? u[1] : rho_out
    U = SVector(ρ, ρ * v[1], ρ * v[2], ρ * (θ / (bk.eq.gamma - one(T)) + T(0.5) * sum(abs2, v)))
    a, ok = _block_equilibrium_parameters(bk.eq, U)
    @inbounds alpha[i], valid[i] = a, ok && _negative_energy_multiplier(a)
    return nothing
end

@inline function _open_write!(i, Y, N, off, ids, alpha, bk)
    j, b = (i - 1) % length(ids) + 1, (i - 1) ÷ length(ids) + 1
    @inbounds Y[(b - 1) * N + ids[j]] = _equilibrium_block(bk, alpha[j], b + off)
    return nothing
end

@inline function _open_section!(i, out, fit, values, offset, samples, dy)
    T = typeof(dy)
    mom, mass = zero(T), zero(T)
    ρmin, ρmax, umin, umax, mmax = T(Inf), T(-Inf), T(Inf), T(-Inf), T(-Inf)
    # Rows per section: span ends k = 0 and samples + 1, interior samples between them, then the centre.
    start = offset + (i - 1) * (samples + 3)
    ends = true
    for k in (0, samples + 1)
        u = _open_at(_open_U, start + k + 1, fit, values, zero(SVector{4, T}))
        ends &= _open_positive(u[1])
        mom += u[2] / 2
        mass += u[1] / 2
    end
    for k in 1:samples
        u = _open_at(_open_U, start + k + 1, fit, values, zero(SVector{4, T}))
        mom += u[2]
        mass += u[1]
        ρmin, ρmax = min(ρmin, u[1]), max(ρmax, u[1])
        umin, umax = min(umin, u[2] / u[1]), max(umax, u[2] / u[1])
        mmax = max(mmax, u[2])
    end
    ρcenter = _open_at(@inline(u -> u[1]), start + samples + 3, fit, values, zero(T))
    peak = _open_positive(ρcenter) ? mmax / ρcenter : T(NaN)
    # A non-positive fitted density at a span end poisons the integrals (and so `valid`); the extrema stay interior.
    mom, mass = ends ? mom : T(NaN), ends ? mass : T(NaN)
    @inbounds out[i] = SVector(mom * dy, mass * dy, mom / mass, ρmin, ρmax, umin, umax, peak)
    return nothing
end

@inline function _open_probe!(i, out, fit, values, offset, gamma)
    @inbounds out[i] = _open_at(@inline(u -> _open_pressure(u, gamma)), offset + i, fit, values, zero(gamma))
    return nothing
end

@inline function _open_force!(i, forces, fit, values, offset, areas, pref)
    Π = _open_at(@inline(u -> SVector(u[5], u[6], u[7])), offset + i, fit, values, zero(SVector{3, typeof(pref)}))
    @inbounds n = areas[i]
    @inbounds forces[i] = SVector((Π[1] - pref) * n[1] + Π[2] * n[2], Π[2] * n[1] + (Π[3] - pref) * n[2])
    return nothing
end

_open_activate(::Nothing, i) = nothing
function _open_activate(devs::BlockDevices, i)
    activate = devs.parts[i].activate
    activate === nothing || activate()
    return nothing
end

function _open_snapshot_moments(devs::BlockDevices{D, W, T}) where {D, W, T}
    core = HyperCloudCore
    N = first(devs.parts).pg.meta.N
    P = SVector{D + 2, T}
    core._foreach_part(devs.parts) do pt
        bs = pt.bs
        buf = core._part_scratch!(pt, P, N)
        foreach_particle(_open_donor!, get_backend(), N,
                         (buf, 1:N, pt.ts.kernel_pde, bs.data, N, bs.nb, first(bs.blocks) - 1))
    end
    sums = core._host_reduce!(+, devs, P, P, zero(P), pt -> parent(core._part_scratch!(pt, P, N)), N)
    _open_activate(devs, 1)
    return copy(view(sums, 1:N))
end

function _open_gather!(p)
    bs = p.bs
    foreach_particle(_open_donor!, get_backend(), length(p.donors),
                     (p.moments, p.donors, p.bk, bs.data, bs.N[], bs.nb, first(bs.blocks) - 1))
end

function _open_apply!(p, plan, c)
    bs = p.bs
    n = length(p.ghosts)
    foreach_particle(_open_alpha!, get_backend(), n,
                     (p.alpha, p.valid, p.fit, p.moments, p.velocities, plan.inlet_count, c.outlet.density, c.temperature, p.bk))
    all(p.valid) || error("open-flow Maxwellian update failed: check for non-positive or non-finite donor density. " *
                         "If the donor density is valid, refine or widen the velocity grid to resolve a decaying boundary Maxwellian.")
    foreach_particle(_open_write!, get_backend(), n * bs.nb,
                     (bs.data, bs.N[], first(bs.blocks) - 1, p.ghosts, p.alpha, p.bk))
end

function _open_measure!(p, plan, c)
    be = get_backend()
    isempty(p.sections) || foreach_particle(_open_section!, be, length(p.sections),
        (p.sections, p.fit, p.moments, length(p.ghosts), c.samples, plan.dy))
    isempty(p.probes) || foreach_particle(_open_probe!, be, length(p.probes),
        (p.probes, p.fit, p.moments, plan.probe_offset, p.bk.eq.gamma))
    isempty(p.forces) || foreach_particle(_open_force!, be, length(p.forces),
        (p.forces, p.fit, p.moments, plan.force_offset, p.areas, c.pressure_ref))
    sections = [(; x, mass_flux = s[1], integrated_density = s[2], mean_velocity = s[3],
                  density_min = s[4], density_max = s[5], velocity_min = s[6], velocity_max = s[7],
                  peak_momentum_over_center_density = s[8])
                for (x, s) in zip(c.sections, Array(p.sections))]
    pressure = Array(p.probes)
    force = isempty(p.forces) ? nothing : Tuple(sum(p.forces))
    bytes = length(p.sections) * sizeof(eltype(p.sections)) + length(p.probes) * sizeof(eltype(p.probes)) +
            (force === nothing ? 0 : sizeof(force))
    valid = all(s -> all(isfinite, values(s)) && s.density_min > 0 && s.integrated_density > 0, sections) &&
            all(_open_positive, pressure) && (force === nothing || all(isfinite, force))
    return (; sections, pressure, force, valid), bytes
end

function _open_steady(metrics, prev, stop)
    metrics.valid && get(prev, :valid, false) || return false
    drag = metrics.force[1]
    dp = metrics.pressure[1] - metrics.pressure[2]
    prev_dp = prev.pressure[1] - prev.pressure[2]
    return abs(drag - prev.force[1]) < stop.rtol * abs(drag) &&
           abs(dp - prev_dp) < stop.rtol * abs(dp) &&
           abs(first(metrics.sections).mean_velocity / stop.mean_velocity - 1) < stop.velocity_rtol
end

function _open_update!(flow::_OpenFlow, devs, t)
    # Copy only compact donor moments between parts, in global block order. The single-part path keeps them on its device.
    combined = flow.combined
    transfer = 0
    if combined !== nothing
        fill!(combined, zero(eltype(combined)))
    end
    for (i, p) in enumerate(flow.parts)
        _open_activate(devs, i)
        _open_gather!(p)
        if combined !== nothing
            combined .+= Array(p.moments)
            transfer += length(combined) * sizeof(eltype(combined))
        end
    end
    _open_activate(devs, 1)
    p = first(flow.parts)
    if combined !== nothing
        copyto!(p.moments, combined)
        transfer += length(combined) * sizeof(eltype(combined))
    end
    metrics, bytes = _open_measure!(p, flow.plan, flow.config)
    for (i, part) in enumerate(flow.parts)
        _open_activate(devs, i)
        if combined !== nothing && i > 1
            copyto!(part.moments, combined)
            transfer += length(combined) * sizeof(eltype(combined))
        end
        _open_apply!(part, flow.plan, flow.config)
    end
    _open_activate(devs, 1)
    stop = flow.config.stop
    flow.converged = stop !== nothing && !isempty(flow.history) && _open_steady(metrics, last(flow.history), stop)
    push!(flow.history, (; time = t, metrics..., transfer_bytes = transfer + bytes + length(flow.parts) * sizeof(Bool)))
    return flow.converged
end

_open_next_time(::Nothing, tmax) = tmax
function _open_next_time(flow::_OpenFlow, tmax::T) where {T}
    next = (length(flow.history) + 1) * flow.config.interval
    return next >= tmax - 4 * eps(T) * tmax ? tmax : next
end
_open_update!(::Nothing, devs, t) = false

_open_check_interval(::Nothing, tmax) = nothing
function _open_check_interval(flow::_OpenFlow, tmax)
    flow.config.interval > 4 * eps(typeof(tmax)) * tmax ||
        throw(ArgumentError("open-flow interval is below the time resolution of this run"))
    return nothing
end

_open_checkpoint(::Nothing, state) = state
_open_checkpoint(flow::_OpenFlow, state) = (; state, open_history = flow.history)
_open_restore!(restore!, ::Nothing, state, pg, stepper) = restore!(state)
function _open_restore!(restore!, flow::_OpenFlow, stored, pg, stepper)
    restore!(stored.state)
    # Core installs the saved particle order, tags and normals. Rebuild every index and fit from that cloud.
    devs = stepper isa BlockDevices ? stepper : nothing
    _open_activate(devs, 1)
    flow.plan, flow.parts, flow.combined = _open_flow_storage(flow.config, pg, stepper)
    _open_activate(devs, 1)
    append!(flow.history, stored.open_history)
    return nothing
end

_open_metadata!(sim, ::Nothing) = sim
function _open_metadata!(sim, flow::_OpenFlow)
    sim.metadata[:open_flow] = Dict{Symbol, Any}(:history => flow.history, :converged => flow.converged,
                                                :donors => flow.plan.donor_count, :ghosts => flow.plan.ghost_count)
    return sim
end
