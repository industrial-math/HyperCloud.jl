# LAB: the hot-wall tube (HyperCloud's wall test: a BGK gas at θ = 1 between diffuse walls at θ = 1 and θ = 2) with and
# without the mass closure.   julia -t 2 --project=dev-cw cw/tube.jl [limiter] [order]
include(joinpath(@__DIR__, "cw.jl"))
lim = length(ARGS) >= 1 ? Symbol(ARGS[1]) : :none
order = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 2
vols = length(ARGS) >= 3 ? Symbol(ARGS[3]) : :shepard
base(; Ns = 50, tau = 1e-2, tmax = 0.5) = Dict{Symbol, Any}(
    :PDE_name => :bgk, :PDE_D => 1, :PDE_gamma => 1.4, :PDE_Nv => 16, :PDE_vmax => 6.0, :PDE_tau => tau,
    :sim_func_name => :run_bgk_simulation, :tmax => tmax, :snapshots => 1,
    :Grid_domain => :rectangular, :Grid_mins => (0.0,), :Grid_maxs => (1.0,), :Grid_Ns => (Ns,),
    :Grid_periodic => false, :Grid_randomness_factor => (0.0,), :Grid_seed => 1, :Grid_mover => :none,
    :Weight_name => :exponential, :Weight_alpha => 1.0, :Weight_range => 2.5,
    :IC_name => :riemann, :IC_uL => (1.0, 0.0, 2.5), :IC_uR => (1.0, 0.0, 2.5), :IC_p0 => (0.5,), :IC_n => (1.0,),
    :Time_CFL => 0.2, :Time_stepper => :ARS222,
    :Scheme_name => :MUSCL, :Scheme_order => order, :Flux_name => :Rusanov, :Limiter_name => lim, :MOOD_criterion => :none)
function mass_change(sim)
    xs = [x[1] for x in sim.x[end]]
    o = sortperm(xs)
    trap(us) = sum((us[o[i]][1] + us[o[i + 1]][1]) / 2 * (xs[o[i + 1]] - xs[o[i]]) for i in 1:length(o) - 1)
    return trap(sim.u[end]) - trap(sim.u[1])
end
θ(u) = 2 * (u[3] - 0.5 * u[2]^2 / u[1]) / (5 * u[1])
bcs = BCD(1 => diffuse_wall(1.0), 2 => diffuse_wall(2.0))
println("limiter $lim, order $order, volumes $vols")
println("  Ns | mode   | mass change (trapezoid) | (cloud volumes) | max θ | ρ at the walls | Σ V K_mass at the last RHS | volumes")
for Ns in (50, 100, 200), mode in (:off, :spread)
    cl = Closure(mode !== :off, mode)
    HCC._RHS_LAB[] = (ts, eq, pg, K, Y, t, full) -> closure!(cl, bcs, ts, eq, pg, K, Y, t, full)
    p = merge(base(; Ns), Dict{Symbol, Any}(:Grid_bc => bcs, :Grid_volumes => vols))
    lim === :VK && (p[:Limiter_mode] = :hard)
    sim = HC.run_bgk_simulation(p)
    HCC._RHS_LAB[] = nothing
    if sim === nothing
        @printf("%4d | %-6s | run failed\n", Ns, mode); continue
    end
    xs = [x[1] for x in sim.x[end]]; o = sortperm(xs); us = sim.u[end]
    # the mass with the cloud's own volumes (the particles of the run are those of the grid, in its order)
    mv(u) = sum(cl.V[i] * u[i][1] for i in eachindex(u) if cl.V[i] > 0)
    vs = sort(unique(round.(cl.V[cl.V .> 0]; sigdigits = 6)))
    @printf("       in the run: Σ V n from %.12f to %.12f at the last stage state (t = %.4f): %+.3e; positions of the output against the grid's: %.1e, %d of %d particles\n",
            cl.M0, cl.M, cl.tlast, cl.M - cl.M0, maximum(abs(cl.x[i][1] - sim.x[end][i][1]) for i in eachindex(sim.x[end])), length(sim.x[end]), length(cl.x))
    @printf("%4d | %-6s | %+.3e | %+.3e | %.4f | %.4f %.4f | rate %+.1e, outside the layer %+.1e | volumes %s (sum %.6f)\n", Ns, mode, mass_change(sim),
            mv(sim.u[end]) - mv(sim.u[1]), maximum(θ, us), us[o[1]][1], us[o[end]][1], cl.rate, cl.bulk, string(vs), sum(cl.V))
end
