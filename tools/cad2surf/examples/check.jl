# Loads the cad2surf example meshes with HyperCloud's readers and builds particle grids on them; then a short 2-D
# Euler run of the cylinder in the channel with the named boundary conditions (smoke test).
#
#   julia --project=<an environment with HyperCloud and StaticArrays> -t 4 tools/cad2surf/examples/check.jl [--no-run]
#
# (e.g. HyperCloud's test environment). Run `bash tools/cad2surf/examples/make_examples.sh` first for the finer
# 3-D meshes (`*_h0.05.msh`, not committed); missing files are skipped. The numbers are printed, not asserted.
using HyperCloud, StaticArrays, LinearAlgebra, Printf
const HC = HyperCloud
const DIR = @__DIR__
const BCD = Dict{String, AbstractBoundaryCondition}


# CAD reference values from the sidecar, read with a regex (HyperCloud has no JSON dependency)
function cad_values(msh)
    text = read(replace(msh, r"\.msh$" => ".json"), String)
    num(key) = (m = match(Regex("\"$key\": ([-+0-9.eE]+)"), text); m === nothing ? NaN : parse(Float64, m[1]))
    bbox = parse.(Float64, split(match(r"\"bbox\": \[([^\]]*)\]", text)[1], ","))
    return (; volume = num("cad_volume"), area2d = num("cad_section_area"), bbox)
end

function grid(name, msh, D, dx, bc)
    ref = cad_values(msh)
    lo, hi = ref.bbox[1:D], ref.bbox[D + 1:2D]
    Ns = ntuple(i -> round(Int, (hi[i] - lo[i]) / dx), D)
    p = Dict{Symbol, Any}(:Grid_domain => :shape, :Grid_shape => "surface_mesh(\"$name\")",
        :Grid_surfaces => Dict(name => SurfaceFile(msh)), :Grid_Ns => Ns, :Grid_periodic => false,
        :Grid_randomness_factor => ntuple(_ -> 0.0, D), :Grid_seed => 1, :Grid_mover => :none, :Grid_bc => bc,
        :Weight_name => :exponential, :Weight_alpha => 1.0, :Weight_range => 2.5)
    ctx = Dict{Symbol, Any}(:T => Float64, :D => D, :M => 1)
    gconf = HC.extract_namespace(p, :Grid)
    t = @elapsed begin
        ctx[:Domain] = HC._build_run_domain(gconf, ctx)
        ctx[:WeightConf] = HC.extract_namespace(p, :Weight)
        pg = build_particle_grid(gconf, ctx)
    end
    dom = ctx[:Domain]
    N = length(pg.core.positions)
    ghost = pg.core.is_boundary
    nint = count(!, ghost)
    vcad = D == 3 ? ref.volume : ref.area2d
    vcloud = sum(pg.core.volumes[k] for k in 1:N if !ghost[k])
    btags = sort!(unique(pg.core.tags[ghost]))
    counts = join(("$t:$(count(k -> ghost[k] && pg.core.tags[k] == t, 1:N))" for t in btags), " ")
    @printf("  grid dx = %g, Ns = %s: %d interior particles, %d ghosts, %.1f s; cloud volume (sum of the interior particle volumes) %.5g, CAD %.5g (rel. %+.2e)\n",
            dx, Ns, nint, N - nint, t, vcloud, vcad, vcloud / vcad - 1)
    println("  named BCs -> tags: ", join(("$k => $(nameof(typeof(v)))" for (k, v) in sort!(collect(dom.bc_map); by = first)), ", "))
    println("  ghosts per tag: ", counts, "; tags without a BC: ", setdiff(btags, keys(dom.bc_map)))
    return p, pg
end

function load(name, msh, D)
    isfile(msh) || (println("$msh: missing (run make_examples.sh), skipped"); return false)
    m = read_surface_mesh(SurfaceFile(msh))
    s = surface_mesh(SurfaceFile(msh))
    ref = cad_values(msh)
    v, vcad = shape_volume(s), D == 3 ? ref.volume : ref.area2d
    println(basename(msh), ": ", length(m.vertices), " vertices, ", length(m.elements), D == 3 ? " triangles" : " segments",
            ", patches ", join(("$k:$n" for (k, n) in enumerate(m.patch_names)), " "),
            m.normals === nothing ? "" : ", CAD normals", m.curvatures === nothing ? "" : ", CAD curvatures")
    @printf("  %s: shape_volume %.6g, CAD %.6g (rel. %+.2e)\n", nameof(typeof(s)), v, vcad, v / vcad - 1)
    return true
end

walls(name, patches) = BCD("$name/$p" => slip_wall() for p in patches)
channel_bc(D) = merge(BCD("channel/inlet" => FixedDirichlet(), "channel/outlet" => ExtrapolationBC(1)),
                      walls("channel", D == 3 ? ("top", "bottom", "cylinder", "front", "back") : ("top", "bottom", "cylinder")))

f(x) = joinpath(DIR, x)
println("== loading and grids ==")
load("channel", f("cylinder_channel_2d.msh"), 2) && grid("channel", f("cylinder_channel_2d.msh"), 2, 0.025, channel_bc(2))
load("vessel", f("vessel_2d.msh"), 2) && grid("vessel", f("vessel_2d.msh"), 2, 0.025, BCD("vessel" => slip_wall()))
load("channel", f("cylinder_channel.msh"), 3) && grid("channel", f("cylinder_channel.msh"), 3, 0.05, channel_bc(3))
load("channel", f("cylinder_channel_h0.05.msh"), 3) && grid("channel", f("cylinder_channel_h0.05.msh"), 3, 0.05, channel_bc(3))
load("vessel", f("vessel_h0.05.msh"), 3) && grid("vessel", f("vessel_h0.05.msh"), 3, 0.05, BCD("vessel" => slip_wall()))

if !("--no-run" in ARGS)
    println("\n== 2-D Euler smoke run: cylinder in the channel, uniform inflow u = 0.5 (Mach 0.42) ==")
    γ, u0 = 1.4, 0.5
    E = 1 / (γ - 1) + u0^2 / 2
    msh = f("cylinder_channel_2d.msh")
    p = Dict{Symbol, Any}(:PDE_name => :euler, :PDE_D => 2, :PDE_gamma => γ, :sim_func_name => :run_simulation,
        :tmax => 0.28, :snapshots => 4,                 # (about 280 steps)
        :Grid_domain => :shape, :Grid_shape => "surface_mesh(\"channel\")", :Grid_surfaces => Dict("channel" => SurfaceFile(msh)),
        :Grid_Ns => (160, 40), :Grid_periodic => false, :Grid_randomness_factor => (0.0, 0.0), :Grid_seed => 1,
        :Grid_mover => :none, :Grid_bc => channel_bc(2),
        :Weight_name => :exponential, :Weight_alpha => 1.0, :Weight_range => 2.5,
        :IC_name => :riemann, :IC_uL => (1.0, u0, 0.0, E), :IC_uR => (1.0, u0, 0.0, E), :IC_p0 => (0.0, 0.0), :IC_n => (1.0, 0.0),
        :Time_CFL => 0.2, :Time_stepper => :RK3,
        :Scheme_name => :MUSCL, :Scheme_order => 2, :Flux_name => :Rusanov, :Limiter_name => :VK, :Limiter_mode => :hard,
        :MOOD_criterion => :none)
    t = @elapsed sim = run_simulation(p)
    if sim === nothing
        println("  the run FAILED (see the log)")
    else
        xs, us = sim.x[end], sim.u[end]
        pr(U) = (γ - 1) * (U[4] - (U[2]^2 + U[3]^2) / (2U[1]))
        dx = 4 / 160
        # mass flux through the columns x ≈ 0.3 and x ≈ 3.7 (both clear of the cylinder): mean ρu times the height 1
        flux(x0) = (k = findall(x -> abs(x[1] - x0) < dx / 2 + 1e-9, xs); sum(us[i][2] for i in k) / length(k))
        steps = get(sim.metadata, :steps, -1)
        @printf("  %d particles, t = %.3f, %d steps (%d snapshots), %.1f s wall; min ρ = %.4f, min p = %.4f, max |u| = %.3f\n",
                length(xs), sim.t[end], steps, length(sim.t), t, minimum(U[1] for U in us), minimum(pr(U) for U in us),
                maximum(hypot(U[2], U[3]) / U[1] for U in us))
        @printf("  mass flux in (x = 0.3) %.5f, out (x = 3.7) %.5f, ratio out/in %.4f (inflow value %.3f)\n",
                flux(0.3), flux(3.7), flux(3.7) / flux(0.3), u0)
        mass(s) = sum(U[1] for U in sim.u[s])        # (equal lattice volumes: the relative change is the mass change)
        @printf("  total mass change %+.3e (relative; inflow minus outflow over the run)\n", mass(length(sim.u)) / mass(1) - 1)
    end
end
