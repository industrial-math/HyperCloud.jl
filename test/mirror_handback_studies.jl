# Opt-in wall studies with the full velocity quadrature. Run under the
# walls-conservative group with HYPERCLOUD_HANDBACK_STUDY=lid,aligned-lid,6,12.
const _HANDBACK_STUDIES = split(get(ENV, "HYPERCLOUD_HANDBACK_STUDY", ""), ',')

struct _ConstantLidVelocity end
(::_ConstantLidVelocity)(x) = Space(0.04, 0.0)
if isdefined(HC.PDEStudioCore, :param_identity)
    HC.PDEStudioCore.param_identity(::_ConstantLidVelocity) = (;)
end

function lid_patch(tag)
    h = 1/24
    y, ny = tag == 3 ? (0.0, -1.0) : (0.5, 1.0)
    return PatchLoad(tag, [(Space((i - 0.5) * h, y), Space(0.0, ny), h) for i in 1:8]; reference_pressure = 1.0)
end

function lid_statistics(eq, pg, state, patches)
    nodes = [HC.velocity_node(eq.eq, j) for j in 1:HC.num_velocities(eq.eq)]
    N = pg.meta.N
    Y = parent(state.data)
    width = length(first(Y))
    interior = [i for i in 1:N if !pg.core.is_boundary[i]]
    bulk = filter(i -> abs(pg.core.positions[i][2] - 0.25) < 0.08, interior)
    stress(i) = sum(q * v[1] * v[2] * Y[(j - 1) ÷ width * N + i][mod1(j, width)] for (j, (v, q)) in enumerate(nodes))
    moment(i) = HyperCloudCore.block_moments(eq, state, i)
    shear = -sum(stress, bulk) / length(bulk)
    velocity = sum(u[2] / u[1] for u in map(moment, bulk)) / length(bulk)
    mass = sum(pg.core.volumes[i] * moment(i)[1] for i in interior)
    load = map(p -> 3patch_load(eq, pg, p, state).force[1], patches)
    return (; shear, velocity, mass, load)
end

# The public block runner saves macroscopic snapshots. Its checkpoints also
# retain the velocity populations needed for the off-diagonal kinetic stress.
function lid_checkpoint(p, dir, target_step)
    HC._INTERRUPT_AT_STEP[] = target_step + 1
    set_checkpointing!(dir; every = 1.0)
    @test (@test_logs (:error, r"Error during BGK") min_level = Base.CoreLogging.Error run_simulation(p)) === nothing
    ck = HC._read_checkpoint(HC.run_checkpoint(p))
    if ck === nothing || ck["loop"].k_step != target_step
        set_checkpointing!(dir; every = 1e-9)
        @test (@test_logs (:error, r"Error during BGK") min_level = Base.CoreLogging.Error run_simulation(p)) === nothing
        ck = HC._read_checkpoint(HC.run_checkpoint(p))
    end
    @test ck["loop"].k_step == target_step
    return ck["state"]
end

function lid_run(mode; times = (2.25, 2.625, 3.0))
    dt = 1 / 1024
    patches = lid_patch.((3, 4))
    selection = mode in (:field, :aligned) ? :mirror_handback : mode === :shared ? true : mode
    field = mode === :field ? _ConstantLidVelocity() : nothing
    p = handback_channel(selection; field, Nv = 24, tmax = last(times) + dt)
    delete!(p, :Time_CFL)
    p[:Time_dt] = dt
    p[:PDE_block_width] = 16
    mode === :aligned && (p[:Flux_name] = :AlignedRusanov)
    mode === :shared && (p[:Flux_shared_wall_tags] = (3, 4))
    ctx = Dict{Symbol, Any}(:D => 2, :M => 16, :T => Float64)
    eq = build_equation(HC.extract_namespace(p, :PDE), ctx)
    bk = BGKBlocks(eq, Val(16))
    grid_conf = HC.extract_namespace(p, :Grid)
    ctx[:Domain] = HC._build_run_domain(grid_conf, ctx)
    ctx[:WeightConf] = HC.extract_namespace(p, :Weight)
    pg = HC.build_run_grid(grid_conf, ctx)
    state = BlockState(bk, pg)
    positions = collect(pg.core.positions[1:pg.meta.N])
    m0 = sum(pg.core.volumes[i] for i in 1:pg.meta.N if !pg.core.is_boundary[i])
    samples = mktempdir() do dir
        try
            results = map(times) do t
                saved = lid_checkpoint(p, dir, round(Int, t / dt))
                restore_checkpoint!(pg, state, saved)
                @test saved.positions == positions
                stats = lid_statistics(bk, pg, state, patches)
                @info "Sliding lid" mode t initial_mass = m0 stats
                flush(stderr)
                stats
            end
            HC._INTERRUPT_AT_STEP[] = 0
            sim = run_simulation(p)
            @test sim !== nothing
            @test sim.t[end] == p[:tmax]
            return results
        finally
            HC._INTERRUPT_AT_STEP[] = 0
            set_checkpointing!(nothing)
        end
    end
    return (; positions, m0, samples)
end

function lid_study()
    runs = map(lid_run, (:mirror_handback, :field, false, true, :shared))
    handback, field, mirror, pairwise, shared = runs
    @test all(r -> r.positions == handback.positions, runs)
    for r in (handback, field)
        last = r.samples[end]
        @test abs(last.mass - r.m0) < 5e-13 * r.m0
        @test last.shear ≈ 0.01607498 rtol = 0.005
        @test last.velocity ≈ 0.02 rtol = 0.01
        @test last.shear ≈ mirror.samples[end].shear rtol = 0.005
        @test abs(last.shear - 0.01607498) < 0.1 * abs(pairwise.samples[end].shear - 0.01607498)
        @test last.load[1] > 0 > last.load[2]
    end
    @test handback.samples[end].shear ≈ field.samples[end].shear rtol = 1e-10
    @test shared.samples[end].shear ≈ 0.01607498 rtol = 0.005
end

_handback_cross(x, y) = x[1] * y[2] - x[2] * y[1]

function annulus_statistics(c)
    C = HyperCloudCore
    (; bk, pg, state, patches) = c
    N = pg.meta.N
    pos = view(parent(pg.core.positions), 1:N)
    ghost = view(parent(pg.core.is_boundary), 1:N)
    data = parent(state.data)
    nodes = [HC.velocity_node(bk.eq, j) for j in 1:HC.num_velocities(bk.eq)]
    width = length(first(data))
    f = [SVector{576}(ntuple(j -> data[(j - 1) ÷ width * N + i][mod1(j, width)], 576)) for i in 1:N]
    bins = zeros(2, 10)
    mass = Lz = 0.0
    for i in eachindex(pos)
        ghost[i] && continue
        x, V = pos[i], pg.core.volumes[i]
        ρ, mx, my, _ = moments(bk.eq, f[i])
        mass += V * ρ
        Lz += V * _handback_cross(x, SVector(mx, my))
        r = norm(x)
        n = x / r
        stress = sum(q * dot(v, n) * _handback_cross(n, v) * f[i][j] for (j, (v, q)) in enumerate(nodes))
        bin = clamp(1 + floor(Int, (r - 1) / 0.05), 1, 10)
        bins[1, bin] += V
        bins[2, bin] += V * 2π * r^2 * stress
    end
    rotation = RigidWallRotation((0.0, 0.0), 0.04)
    trace = map(patches) do patch
        R = pg.meta.R
        lo, hi = C._load_box(patch.points, R)
        donors = C._bin_points(pos, ghost, N, lo, hi, R, pg.domain.L_wrap, pg.domain.invL_wrap)
        torque = 0.0
        for (x, n, A) in zip(patch.points, patch.normals, patch.weights)
            interior, _ = C._fit_at(donors, pos, f, x, R, 1)
            w = patch.tag == 1 ? rotation(x) : zero(x)
            w -= dot(w, n) * n
            E = first(equilibrium(bk.eq, SVector(1.0, w[1], w[2], 1 + sum(abs2, w) / 2)))
            mass_out = mass_in = L_out = L_in = 0.0
            for (j, (v, q)) in enumerate(nodes)
                vn, ℓ = dot(v, n), _handback_cross(x, v)
                out = q * max(vn, 0) * interior[j]
                enter = q * min(vn, 0) * E[j]
                mass_out += out
                mass_in += enter
                L_out += out * ℓ
                L_in += enter * ℓ
            end
            torque += A * (L_out - mass_out / mass_in * L_in)
        end
        torque
    end
    return (; mass, Lz, fitted = annulus_torque(c), trace, radial_torque = bins[2, :] ./ bins[1, :])
end

function annulus_stage_mass(c)
    N, nb = c.pg.meta.N, c.state.nb
    return map(c.ts.stages.K_E_stages) do rhs
        contributions = [c.pg.core.volumes[i] * HyperCloudCore.block_moments(c.bk, parent(rhs), N, nb, i)[1]
                         for i in 1:N if !c.pg.core.is_boundary[i]]
        return (; rate = sum(contributions), scale = sum(abs, contributions))
    end
end

function annulus_study(gap_cells)
    ref = 0.1002706
    imbalance_ref = 0.10026513
    h = 0.5 / gap_cells
    segments = map(r -> 4cld(ceil(Int, 2π * r / h), 4), (1.0, 1.5))
    mktempdir() do dir
        file = annulus_surface(joinpath(dir, "annulus.msh"), segments)
        C = HyperCloudCore
        function prepared_case(conservative)
            p = annulus_params(file; gap_cells, Nv = 24, tmax = 3.0, conservative)
            p[:Scheme_conservative_plain_weights] = true
            c = annulus_block_case(p, Val(16))
            C.prepare_geometry!(c.scheme, c.pg)
            prepare_patch_loads!(c.bk, c.pg, c.patches)
            return c
        end
        reference = prepared_case(:mirror_handback)
        N = reference.pg.meta.N
        slots = C._last_live_slot(view(parent(reference.pg.neighbor.ranges), 1:N))
        weights(c) = view(parent(c.scheme.dweights), 1:slots)
        dt = 0.35min(h / 5, C.get_time_step(reference.pg, reference.bk, reference.scheme, reference.state))
        runs = map((:mirror_handback, false, true)) do conservative
            c = conservative === :mirror_handback ? reference : prepared_case(conservative)
            @test c.pg.core.positions[1:N] == reference.pg.core.positions[1:N]
            @test c.pg.neighbor.ranges[1:N] == reference.pg.neighbor.ranges[1:N]
            @test c.pg.neighbor.indices[1:slots] == reference.pg.neighbor.indices[1:slots]
            if conservative === false
                # Bare mirror transport otherwise projects the band too. Keep reciprocal
                # sorting and use the exact coefficients of the wall-face geometry.
                copyto!(weights(c), weights(reference))
            end
            @test isequal(weights(c), weights(reference))
            m0 = sum(c.pg.core.volumes[i] * HyperCloudCore.block_moments(c.bk, c.state, i)[1]
                     for i in 1:c.pg.meta.N if !c.pg.core.is_boundary[i])
            t = 0.0
            samples = map((2.25, 2.625, 3.0)) do target
                annulus_advance!(c, t, target, dt)
                t = target
                result = annulus_statistics(c)
                stages = annulus_stage_mass(c)
                @info "Free-molecular annulus" gap_cells conservative dt t initial_mass = m0 result stages
                flush(stderr)
                if conservative === :mirror_handback
                    for stage in stages
                        @test abs(stage.rate) <= 64eps(Float64) * max(m0 / 0.5, stage.scale)
                    end
                end
                return result
            end
            @test isequal(weights(c), weights(reference))
            return (; m0, samples)
        end
        handback, mirror, pairwise = runs
        a, b = handback.samples[1], handback.samples[end]
        torque(q) = (q[2] - q[1]) / 2
        @test abs(b.mass - handback.m0) <= 5e-13 * handback.m0
        @test b.trace[1] < 0 < b.trace[2]
        @test b.fitted[1] < 0 < b.fitted[2]
        @test torque(b.trace) ≈ ref rtol = 0.01
        @test abs(sum(b.trace)) / imbalance_ref <= 0.015
        tol = gap_cells == 6 ? 0.03 : 0.01
        @test torque(b.fitted) ≈ ref rtol = tol
        @test abs(sum(b.fitted)) / imbalance_ref <= tol
        @test b.Lz ≈ mirror.samples[end].Lz rtol = 0.005
        @test torque(b.fitted) ≈ torque(mirror.samples[end].fitted) rtol = 0.005
        @test abs(torque(b.fitted) - ref) < abs(torque(pairwise.samples[end].fitted) - ref)
        @test maximum(abs.(b.trace .- a.trace)) / imbalance_ref < 0.0025
        @test maximum(abs.(b.fitted .- a.fitted)) / imbalance_ref < 0.0025
        @test abs(b.Lz - a.Lz) / 0.75 < 5e-5
    end
end

if "lid" in _HANDBACK_STUDIES
    @testset "Free-molecular periodic sliding lid" lid_study()
end
if "aligned-lid" in _HANDBACK_STUDIES
    @testset "AlignedRusanov sliding lid" begin
        result = lid_run(:aligned; times = (3.0,))
        final = only(result.samples)
        @test final.shear ≈ 0.01607498 rtol = 0.005
        @test abs(final.mass - result.m0) <= 64eps(Float64) * result.m0
    end
end
for g in (6, 12)
    if string(g) in _HANDBACK_STUDIES
        @testset "Free-molecular annulus, gap/h = $g" annulus_study(g)
    end
end
