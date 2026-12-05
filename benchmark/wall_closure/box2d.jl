# LAB: the mass closure in 2-D, standard pipeline: a single BGK gas in the orifice vessel (a chamber at rest emptying
# through an opening into a chamber at 1e-4 of its density, all walls diffuse at the gas temperature, closed vessel),
# jittered cloud. Velocities in units of the thermal speed (θ = 1), t = 0.3 corresponds to the mixture run's 0.012.
#   julia -t 4 --project=dev-cw cw/box2d.jl MODE VOLUMES NX NY [key=value...]      MODE: off | spread
include(joinpath(@__DIR__, "cw.jl"))
using Serialization
mode = Symbol(ARGS[1]); vols = Symbol(ARGS[2]); NX = parse(Int, ARGS[3]); NY = parse(Int, ARGS[4])
extra = Dict{Symbol, Any}()
for a in ARGS[5:end]
    k, v = split(a, "="; limit = 2)
    extra[Symbol(k)] = eval(Meta.parse(v))
end
tag = String(get(extra, :tag, "")); delete!(extra, :tag)
capv = Float64(get(extra, :cap, 0.5)); delete!(extra, :cap)
defect = Symbol(get(extra, :defect, :full)); delete!(extra, :defect)
normal = Bool(get(extra, :normal, true)); delete!(extra, :normal)
wall = diffuse_wall(1.0)
bcs = BCD(1 => wall, 2 => wall, 3 => wall, 4 => wall, 5 => wall)
p = Dict{Symbol, Any}(
    :PDE_name => :bgk, :PDE_D => 2, :PDE_gamma => 5 / 3, :PDE_Nv => 8, :PDE_vmax => 6.0, :PDE_tau => 1e-2,
    :T => Float64, :sim_func_name => :run_bgk_simulation, :tmax => 0.3, :snapshots => 2,
    :Grid_domain => :shape,
    :Grid_shape => "Cuboid((T(0), T(0)), (T(1.5), T(1))) - Tagged(Cuboid((T(0.45), T(-0.1)), (T(0.55), T(0.45))), 5)" *
                   " - Tagged(Cuboid((T(0.45), T(0.55)), (T(0.55), T(1.1))), 5)",
    :Grid_mins => (0.0, 0.0), :Grid_maxs => (1.5, 1.0), :Grid_Ns => (NX, NY), :Grid_periodic => false,
    :Grid_bc => bcs, :Grid_randomness_factor => (0.2, 0.2), :Grid_seed => 21, :Grid_mover => :none, :Grid_volumes => vols,
    :Weight_name => :exponential, :Weight_alpha => 1.0, :Weight_range => 3.5,
    :IC_name => :riemann, :IC_uL => (1.0, 0.0, 0.0, 1.5), :IC_uR => (1e-4, 0.0, 0.0, 1.5e-4), :IC_p0 => (0.45, 0.5), :IC_n => (1.0, 0.0),
    :Time_CFL => 0.3, :Time_stepper => :ARS222,
    :Scheme_name => :MUSCL, :Scheme_order => 2, :Scheme_MLS_order => 2, :Flux_name => :Rusanov,
    :Limiter_name => :VK, :Limiter_mode => :hard, :MOOD_criterion => :none)
merge!(p, extra)

mutable struct Track
    M0::Float64; M::Float64; L0::Float64; L::Float64; calls::Int; tsum::Float64
end
tr = Track(NaN, NaN, NaN, NaN, 0, 0.0)
cl = Closure(mode !== :off, mode; cap = capv, defect = defect, normal = normal)
HCC._RHS_LAB[] = function (ts, eq, pg, K, Y, t, full)
    N = pg.meta.N; V = pg.core.volumes; isb = pg.core.is_boundary; x = pg.core.positions
    tr.M = sum(V[i] * mass(eq, Y[i]) for i in 1:N if !isb[i])
    tr.L = sum(V[i] * mass(eq, Y[i]) for i in 1:N if !isb[i] && x[i][1] < 0.45)
    isnan(tr.M0) && (tr.M0 = tr.M; tr.L0 = tr.L)
    tr.calls += 1
    tr.tsum += @elapsed closure!(cl, bcs, ts, eq, pg, K, Y, t, full)
    return nothing
end
t = @elapsed sim = HC.run_bgk_simulation(p)
HCC._RHS_LAB[] = nothing
sim === nothing && (println("RESULT run failed"); exit(1))
us = sim.u[end]
θ(u) = (u[4] - 0.5 * (u[2]^2 + u[3]^2) / u[1]) / (1.5 * u[1])
dense = [u for u in us if u[1] > 1e-3]
@printf("RESULT %s %s (%d, %d): %d particles, %d RHS calls, %.0f s (closure %.0f s)\n", mode, vols, NX, NY, length(us), tr.calls, t, tr.tsum)
@printf("  content: %.8f -> %.8f (%+.3e relative); left of x = 0.45: %.6f of the initial one; volume %.5f\n", tr.M0, tr.M, tr.M / tr.M0 - 1, tr.L / tr.L0, sum(cl.V))
@printf("  density: max %.4f, min %.2e; temperature where ρ > 1e-3: %.3f – %.3f; host against kernel divergence %.1e; largest |μ| %.2e, left out by the cap %.1e\n",
        maximum(u -> u[1], us), minimum(u -> u[1], us), extrema(θ, dense)..., cl.check, cl.maxrel, cl.capped)
@printf("  factors: mean |μ| %.2e, %d of %d cut by the cap (%.1e)\n", cl.sμ / max(cl.nμ, 1), cl.ncap, cl.nμ, cl.cap)
@printf("  ledger (Σ over the calls): rate before %+.3e, −Σ r of the band %+.3e, applied %+.3e, no inflow to scale %+.3e, rate after %+.3e, Σ |before + Σ r| %.3e\n", cl.led[1], -cl.led[2], cl.led[3], cl.led[4], cl.led[5], cl.led[6])
tag == "" || serialize(joinpath(@__DIR__, "out_" * tag * ".jls"), (x = sim.x[end], u = sim.u[end], M = (tr.M0, tr.M), L = (tr.L0, tr.L)))
