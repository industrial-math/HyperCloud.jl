# LAB (see cw.jl): the wall closure in 2-D, standard pipeline: a single BGK gas in the orifice vessel (a chamber at rest
# emptying through an opening into a chamber at 1e-4 of its density, all walls diffuse at the gas temperature, closed
# vessel), jittered cloud. Velocities in units of the thermal speed (θ = 1), t = 0.3 corresponds to the mixture run's 0.012.
#   julia -t 6 --project=<env> box2d.jl NX NY [volumes=:mls closure=true corner=:pair cap=2.0 normal=true tag="…" key=value…]
include(joinpath(@__DIR__, "cw.jl"))
using Serialization
NX = parse(Int, ARGS[1]); NY = parse(Int, ARGS[2])
extra = Dict{Symbol, Any}()
for a in ARGS[3:end]
    k, v = split(a, "="; limit = 2)
    extra[Symbol(k)] = eval(Meta.parse(v))
end
opt!(k, default) = (v = get(extra, k, default); delete!(extra, k); v)
tag = String(opt!(:tag, "")); vols = Symbol(opt!(:volumes, :mls))
cl = Closure(closure = Bool(opt!(:closure, true)), corner = Symbol(opt!(:corner, :off)), cap = Float64(opt!(:cap, 2.0)),
             defect = Symbol(opt!(:defect, :full)), normal = Bool(opt!(:normal, true)), first = Bool(opt!(:first, false)))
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

# the content of the left chamber, with the grid's volumes and in the grid's order (the output is in another order)
mutable struct Track
    L0::Float64; L::Float64; tsum::Float64
end
tr = Track(NaN, NaN, 0.0)
HCC._RHS_LAB[] = function (ts, eq, pg, K, Y, t, full)
    N = pg.meta.N; V = pg.core.volumes; isb = pg.core.is_boundary; x = pg.core.positions
    tr.L = sum(V[i] * mass(eq, Y[i]) for i in 1:N if !isb[i] && x[i][1] < 0.45)
    isnan(tr.L0) && (tr.L0 = tr.L)
    tr.tsum += @elapsed closure!(cl, bcs, ts, eq, pg, K, Y, t, full)
    return nothing
end
t = @elapsed sim = HC.run_bgk_simulation(p)
HCC._RHS_LAB[] = nothing
sim === nothing && (println("RESULT run failed"); exit(1))
us = sim.u[end]
θ(u) = (u[4] - 0.5 * (u[2]^2 + u[3]^2) / u[1]) / (1.5 * u[1])
dense = [u for u in us if u[1] > 1e-3]; isempty(dense) && (println("RESULT not finite"); exit(1))
@printf("RESULT (%d, %d) %s volumes, closure %s, corner %s, cap %.1f, normal %s, first %s: %d particles, %d RHS calls, %.0f s (lab pass %.0f s)\n", NX, NY, vols,
        cl.closure, cl.corner, cl.cap, cl.normal, cl.first, length(us), cl.calls, t, tr.tsum)
@printf("  content: %.8f -> %.8f (%+.3e relative); left of x = 0.45: %.6f of the initial one\n", cl.M0, cl.M, cl.M / cl.M0 - 1, tr.L / tr.L0)
@printf("  density: max %.4f, min %.2e; temperature where ρ > 1e-3: %.3f – %.3f\n", maximum(u -> u[1], us), minimum(u -> u[1], us), extrema(θ, dense)...)
report(cl)
tag == "" || serialize(joinpath(@__DIR__, "out_" * tag * ".jls"), (x = sim.x[end], u = sim.u[end], M = (cl.M0, cl.M), L = (tr.L0, tr.L)))
