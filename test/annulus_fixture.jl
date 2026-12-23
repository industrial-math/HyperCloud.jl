# A fixed polygonal annulus in Gmsh 2.2 ASCII with two named physical groups.
function annulus_surface(path, segments)
    open(path, "w") do io
        println(io, "\$MeshFormat\n2.2 0 8\n\$EndMeshFormat")
        println(io, "\$PhysicalNames\n2\n1 10 \"inner\"\n1 20 \"outer\"\n\$EndPhysicalNames")
        println(io, "\$Nodes\n", sum(segments))
        offset = 0
        for (r, n, direction) in zip((1.0, 1.5), segments, (-1, 1))
            for i in 1:n
                angle = direction * 2(i - 1) / n
                println(io, offset + i, " ", r * cospi(angle), " ", r * sinpi(angle), " 0")
            end
            offset += n
        end
        println(io, "\$EndNodes\n\$Elements\n", sum(segments))
        offset = 0
        for (patch, n) in enumerate(segments)
            for i in 1:n
                println(io, offset + i, " 1 2 ", 10patch, " ", patch, " ", offset + i, " ", offset + mod1(i + 1, n))
            end
            offset += n
        end
        println(io, "\$EndElements")
    end
    return SurfaceFile(path)
end

function annulus_params(file; gap_cells, Nv, speed = 0.04, tau = Inf, tmax = 0.03, conservative = true)
    rotation = RigidWallRotation((0.0, 0.0), speed)
    rest = (1.0, 0.0, 0.0, 1.0)
    return Dict{Symbol, Any}(
        :sim_func_name => :run_simulation, :tmax => tmax, :snapshots => 2,
        :PDE_name => :bgk, :PDE_D => 2, :PDE_gamma => 2.0, :PDE_Nv => Nv, :PDE_vmax => 5.0, :PDE_tau => tau,
        :Grid_domain => :shape, :Grid_surfaces => Dict("annulus" => file), :Grid_shape => "surface_mesh(\"annulus\")",
        :Grid_bc => Dict("annulus/inner" => diffuse_wall(1.0; velocity_field = rotation, conservative),
                         "annulus/outer" => diffuse_wall(1.0; conservative)),
        :Grid_Ns => (6gap_cells, 6gap_cells), :Grid_volumes => :mls, :Grid_randomness_factor => (0.0, 0.0),
        :Weight_name => :exponential, :Weight_alpha => 1.0, :Weight_range => 2.5,
        :IC_name => :riemann, :IC_uL => rest, :IC_uR => rest, :IC_p0 => (0.0, 0.0),
        :Time_stepper => isinf(tau) ? :RK2 : :ARS222, :Time_CFL => 0.35,
        :Scheme_name => :MUSCL, :Scheme_order => 2, :Flux_name => :Rusanov, :Limiter_name => :none, :MOOD_criterion => :none)
end

# Use the same named-domain, grid and flux builders as the runner. Advance the state
# explicitly so the diagnostic can read the block distribution at each sample.
function annulus_block_case(p, ::Val{W}) where {W}
    hc = HyperCloud
    ctx = Dict{Symbol, Any}(:D => 2, :T => Float64, :M => W)
    eq = build_equation(hc.extract_namespace(p, :PDE), ctx)
    bk = BGKBlocks(eq, Val(W))
    gc = hc.extract_namespace(p, :Grid)
    ctx[:Domain] = hc._build_run_domain(gc, ctx)
    ctx[:WeightConf] = hc.extract_namespace(p, :Weight)
    pg = hc.build_run_grid(gc, ctx)
    ctx[:Grid] = pg
    ctx[:Equation] = bk
    flux = hc._run_flux(hc.extract_namespace(p, :Flux), ctx)
    order = p[:Scheme_order]
    scheme = MUSCL(Float64, 2, W, order, NoLimiter(), flux; streamed = true,
                   conservative_plain_weights = get(p, :Scheme_conservative_plain_weights, false))
    tableau = build_tableau(hc.extract_namespace(p, :Time), ctx)
    explicit, implicit = hc.bgk_sources(bk, tableau)
    ts = BlockTimeStepper(bk, scheme, MOOD(), (explicit..., implicit...), tableau)
    state = BlockState(bk, pg)
    f = first(equilibrium(eq, SVector(1.0, 0.0, 0.0, 1.0)))
    set_block_states!((x, b) -> State{W, Float64}(ntuple(j -> f[(b - 1) * W + j], Val(W))), state, pg)
    patches = ntuple(tag -> PatchLoad(pg.geometry.shape, tag; reference_pressure = 1.0), 2)
    return (; bk, pg, ts, state, patches, scheme)
end

function annulus_advance!(c, tstart, tend, dt)
    t = tstart
    while t < tend
        d = min(dt, tend - t)
        c.ts(c.bk, c.pg, c.state, t, d)
        t += d
    end
    return nothing
end

function annulus_torque(c)
    # The final RK candidate applies mirror BCs on the same static cloud. Its
    # stored ghosts already correspond to the final interior state.
    return map(c.patches) do patch
        only(patch_load(c.bk, c.pg, patch, c.state; timestepper = c.ts).torque)
    end
end
