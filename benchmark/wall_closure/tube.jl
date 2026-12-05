# LAB (see cw.jl): the hot-wall tube (HyperCloud's wall test: a BGK gas at θ = 1 between diffuse walls at θ = 1 and
# θ = 2) with and without the wall closure.   julia -t 2 --project=<env> tube.jl [limiter] [order] [volumes]
include(joinpath(@__DIR__, "cw.jl"))
lim = length(ARGS) >= 1 ? Symbol(ARGS[1]) : :none
order = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 2
vols = length(ARGS) >= 3 ? Symbol(ARGS[3]) : :mls
corner = length(ARGS) >= 4 ? Symbol(ARGS[4]) : :off
normal = length(ARGS) >= 5 ? parse(Bool, ARGS[5]) : true
pfirst = length(ARGS) >= 6 ? parse(Bool, ARGS[6]) : false
base(; Ns = 50, tau = 1e-2, tmax = 0.5) = Dict{Symbol, Any}(
    :PDE_name => :bgk, :PDE_D => 1, :PDE_gamma => 1.4, :PDE_Nv => 16, :PDE_vmax => 6.0, :PDE_tau => tau,
    :sim_func_name => :run_bgk_simulation, :tmax => tmax, :snapshots => 1,
    :Grid_domain => :rectangular, :Grid_mins => (0.0,), :Grid_maxs => (1.0,), :Grid_Ns => (Ns,),
    :Grid_periodic => false, :Grid_randomness_factor => (0.0,), :Grid_seed => 1, :Grid_mover => :none,
    :Weight_name => :exponential, :Weight_alpha => 1.0, :Weight_range => 2.5,
    :IC_name => :riemann, :IC_uL => (1.0, 0.0, 2.5), :IC_uR => (1.0, 0.0, 2.5), :IC_p0 => (0.5,), :IC_n => (1.0,),
    :Time_CFL => 0.2, :Time_stepper => :ARS222,
    :Scheme_name => :MUSCL, :Scheme_order => order, :Flux_name => :Rusanov, :Limiter_name => lim, :MOOD_criterion => :none)
# the mass by the trapezoid rule over the sorted cloud (independent of the cloud's volumes)
function mass_change(sim)
    xs = [x[1] for x in sim.x[end]]
    o = sortperm(xs)
    trap(us) = sum((us[o[i]][1] + us[o[i + 1]][1]) / 2 * (xs[o[i + 1]] - xs[o[i]]) for i in 1:length(o) - 1)
    return trap(sim.u[end]) - trap(sim.u[1])
end
θ(u) = 2 * (u[3] - 0.5 * u[2]^2 / u[1]) / (5 * u[1])
bcs = BCD(1 => diffuse_wall(1.0), 2 => diffuse_wall(2.0))
println("limiter $lim, order $order, volumes $vols, corner $corner, normal $normal, first $pfirst")
println("  Ns | closure | mass change (trapezoid) | Σ V n in the run | max θ | ρ at the walls | mean |μ|")
for Ns in (50, 100, 200, 400), on in (false, true)
    cl = Closure(closure = on, cap = Inf, corner = corner, normal = normal, first = pfirst)
    HCC._RHS_LAB[] = (ts, eq, pg, K, Y, t, full) -> closure!(cl, bcs, ts, eq, pg, K, Y, t, full)
    p = merge(base(; Ns), Dict{Symbol, Any}(:Grid_bc => bcs, :Grid_volumes => vols))
    lim === :VK && (p[:Limiter_mode] = :hard)
    sim = HC.run_bgk_simulation(p)
    HCC._RHS_LAB[] = nothing
    if sim === nothing
        @printf("%4d | %-5s | run failed\n", Ns, on); continue
    end
    xs = [x[1] for x in sim.x[end]]; o = sortperm(xs); us = sim.u[end]
    at(x0) = (i = argmin(abs.(xs .- x0)); θ(us[i]))
    @printf("%4d | %-5s | %+.3e | %+.3e | %.4f | %.4f %.4f | %.2e | θ at 0, 0.5, 0.9, 1: %.4f %.4f %.4f %.4f\n", Ns, on, mass_change(sim), cl.M - cl.M0, maximum(θ, us),
            us[o[1]][1], us[o[end]][1], cl.smu / max(cl.nmu, 1), at(0.0), at(0.5), at(0.9), at(1.0))
end
