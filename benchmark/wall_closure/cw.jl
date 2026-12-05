# WORK IN PROGRESS (2026-12-05), not part of the package: a host-side prototype of a mass-closing diffuse wall, in the
# standard pipeline, for a single BGK gas. It needs the lab hook `HyperCloudCore._RHS_LAB` (a host pass after the flux
# pass of `compute_explicit_rhs!`), which exists only on HyperCloudCore's branch `claude/conservative-wall`.
#
# The scheme's mass budget, with the face vectors S_ij = 2 V_i c_ij (zero-sum weights, V_ghost = 0), is exact:
#     dM/dt = −Σ_i Σ_{ghost g} S_ig ⋅ F*_ig  −  Σ_{pairs of interior particles} (S_ij + S_ji) ⋅ F*_ij
# (checked: the host's divergence equals the kernel's to 4e-15). The second sum vanishes where the face vectors are
# antisymmetric (a lattice with uniform volumes) and lives where the volumes vary, which is next to the walls.
# The pieces of this sum do not vanish particle by particle or ghost by ghost for a consistent solution (they cancel over
# the depth of the wall layer, as mirror images), so the closure spreads over the stencil:
#   band  = interior particles with a layer particle in the stencil, layer = those with a ghost in the stencil;
#   r_q   = mass[ Σ_g (S_qg⋅n)(n⋅F*_qg) + Σ_j σ ((S_qj + S_jq)⋅n)(n⋅F*_qj) ]   (σ = ½ inside the band, 1 at its edge; n the
#           wall normal: `normal = true`);
#   G_p   = −2 Σ_g c_pg ⋅ F*_pg[ghost side]: what a layer particle receives from the wall's ghosts, e_p = V_p mass(G_p);
#   K_p  += μ_p G_p,   μ_p = Σ_{layer q in the stencil of p, and p} r_q / Z_q,   Z_q = Σ_{layer p' in the stencil of q, and q} e_p',
#           after the band particles outside the layer have handed their residual to the layer particles of their stencil.
# So Σ_p μ_p e_p = Σ_q r_q: the layer gets back what the band lost, as a local scaling of the wall's emission. Nothing
# of the wall (temperature, normal of the particle) enters besides the mass functional.
#
# What was measured (tube.jl, box2d.jl):
#   1-D tube between a cold and a hot diffuse wall (MUSCL2, ARS222, no limiter), mass change by the trapezoid rule at
#   N = 50 / 100 / 200: +6.97e-3 / +3.60e-3 / +1.89e-3 without; with the closure and `:Grid_volumes => :mls`
#   −7.8e-5 / −2.2e-5 / −6.3e-6 (second order), and Σ V n of the run constant to 2e-13. With the default Shepard volumes
#   Σ V n is constant too but the trapezoid mass still changes by +4.4e-3 at N = 50: Shepard gives a particle on the wall
#   a whole cell (a first-order quadrature), so what is conserved is not the mass.
#   2-D orifice vessel, closed, single gas, dx = 1/55, 8² velocities, VK limiter, MLS volumes; content change, and what
#   is left in the left chamber:   jittered 83 × 55: −2.01 % (0.928) → −0.04 % (0.952);   jittered 82 × 55: +2.82 % (0.951)
#   → +1.02 % (0.956);   lattice 83: −1.74 % (0.922) → +0.34 % (0.948, factor capped at 0.5; with a cap of 2 or none the run blows
#   up);   lattice 82: +1.46 % (0.936) → +0.20 % (0.947).
#   What is left on the 82-column cloud is in the tangential parts of the ghost faces (the ledger: the normal parts hold
#   40 % of the scheme's mass rate there, 98 % on the 83-column cloud): faces at the ends of the opening's walls, which
#   are 5.5 particles long with a sonic jet along them. With the full face terms and a cap of 2 all four runs blow up.
#
#   julia -t 2 --project=<env> benchmark/wall_closure/tube.jl none 2 mls
#   julia -t 6 --project=<env> benchmark/wall_closure/box2d.jl spread mls 83 55 cap=2.0        (MODE: off | spread)
using HyperCloud, StaticArrays, Printf, LinearAlgebra
const HC = HyperCloud
const HCC = HyperCloud.HyperCloudCore

mutable struct Closure
    on::Bool
    mode::Symbol          # :spread (over the stencil's layer particles) or :self (each particle its own residual)
    calls::Int
    maxrel::Float64       # largest |source| / |K| seen (mass rate), a size check
    check::Float64        # largest relative difference between the host's divergence and the kernel's
    leak::Float64         # ∫ of the layer residual over the run (Σ r dt is not available here: last value)
    V::Vector{Float64}    # the cloud's volumes (copied at the first call)
    x::Vector{Any}
    rate::Float64         # Σ V K_mass after the closure, last call
    bulk::Float64         # the same over the particles outside the layer
    M0::Float64           # Σ V mass(Y) at the first call and at the last one (stage states)
    M::Float64
    tlast::Float64
    cap::Float64          # the largest |μ| applied
    capped::Float64       # Σ of the mass rates the cap left out, over the calls
    nμ::Int; sμ::Float64; ncap::Int      # factors applied, Σ |μ|, how many the cap cut
    defect::Symbol        # the pair defects of the interior in the residual: :full, :vol (the volume part), :none
    normal::Bool          # only the flux along the wall normal counts
    led::Vector{Float64}  # ledger, summed over the calls: rate before, Σ r of the band, applied, no inflow to scale, rate after, |rate| of the bulk
end
Closure(on, mode; cap = 0.5, defect = :full, normal = true) =
    Closure(on, mode, 0, 0.0, 0.0, 0.0, Float64[], Any[], 0.0, 0.0, NaN, NaN, NaN, cap, 0.0, 0, 0.0, 0, defect, normal, zeros(6))

mass(eq, U) = HC.moments(eq, U)[1]

# the numerical flux of the pair of `i` with its slot `k`, as `_flux_loop` forms it, and the part of it that the
# neighbour's side carries (the flux is linear in the two interface states: the same flux with the particle's side zero)
function pair_flux(muscl::HCC.MUSCL{D, M, T, B, MAXO}, eq, pg, U, strategy, i, k) where {D, M, T, B, MAXO}
    dist_k = HCC.get_distances(pg)[k]
    j = pg.neighbor.indices[k]
    degree = Val(max(1, MAXO - 1))
    oi, oj = HCC._get_interface_orders(strategy, pg, i, j)
    pi_ = HCC.mask_basis(HCC.build_basis(degree,  T(0.5) * dist_k), oi, Val(D))
    pj_ = HCC.mask_basis(HCC.build_basis(degree, -T(0.5) * dist_k), oj, Val(D))
    fij = U[i] + sum(muscl.gradients[i] .* pi_)
    fji = U[j] + sum(muscl.gradients[j] .* pj_)
    w_k = muscl.dweights[k]
    below = MAXO == 1 || pg.core.particle_orders[i] < MAXO || pg.core.particle_orders[j] < MAXO
    dir = HCC._dissipation_direction(muscl.flux, w_k, dist_k, below)
    fL, fR, FL, FR = HCC.sort_flux(fij, fji, HCC.flux(eq, fij), HCC.flux(eq, fji), dir)
    F = muscl.flux(fL, fR, FL, FR, eq)
    z = zero(fij)
    gL, gR, GL, GR = HCC.sort_flux(z, fji, HCC.flux(eq, z), HCC.flux(eq, fji), dir)
    return F, muscl.flux(gL, gR, GL, GR, eq), w_k, j
end
contract(S, F) = sum(S[d] * F[d] for d in eachindex(S))

# The closure after a full flux pass. Residual of a band particle q (an interior particle with a layer particle in its
# stencil, a layer particle being one with a ghost in its stencil):
#     r_q = mass[ Σ_g S_qg ⋅ F*_qg + Σ_{interior j} σ_qj (S_qj + S_jq) ⋅ F*_qj ],   σ = ½ between band particles, 1 otherwise
# (Σ_q r_q is the mass rate of everything that touches the band). What a layer particle p receives through its ghost
# pairs, G_p = −2 Σ_g c_pg ⋅ F*_pg[ghost side], with the mass e_p = V_p mass(G_p), is scaled by 1 + μ_p,
#     μ_p = Σ_{q ∈ {p} ∪ stencil(p), band} r_q / Z_q,     Z_q = Σ_{p' ∈ {q} ∪ stencil(q), layer} e_p',
# so that Σ_p μ_p e_p = Σ_q r_q: the layer gets back exactly what the band lost.
function closure!(cl::Closure, bcs, ts, eq, pg, K, Y, t, full)
    full || error("the lab closure has no partial pass")
    cl.calls += 1
    if isempty(cl.V)
        cl.V = Float64.(pg.core.volumes[1:pg.meta.N]); cl.x = Any[pg.core.positions[i] for i in 1:pg.meta.N]
    end
    cl.M = sum(pg.core.volumes[p] * mass(eq, Y[p]) for p in 1:pg.meta.N if !pg.core.is_boundary[p]); cl.tlast = t
    isnan(cl.M0) && (cl.M0 = cl.M)
    if !cl.on
        cl.rate = sum(pg.core.volumes[p] * mass(eq, K[p]) for p in 1:pg.meta.N if !pg.core.is_boundary[p])
        return nothing
    end
    muscl = ts.divergence_interpolator
    N = pg.meta.N; isb = pg.core.is_boundary; V = pg.core.volumes
    before = sum(V[p] * mass(eq, K[p]) for p in 1:N if !isb[p])
    idx = pg.neighbor.indices; rng = pg.neighbor.ranges; strategy = ts.mood.strategy
    layer = [!isb[p] && any(isb[idx[k]] for k in rng[p]) for p in 1:N]
    band  = [!isb[p] && (layer[p] || any(layer[idx[k]] for k in rng[p])) for p in 1:N]
    r = zeros(N); e = zeros(N); G = fill(zero(Y[1]), N)
    Threads.@threads for p in 1:N
        band[p] || continue
        Fp = HCC.flux(eq, Y[p]); div = zero(Y[p]); rp = 0.0; Gp = zero(Y[p])
        DD = length(pg.core.normals[p]); Tacc = zeros(DD, DD); Smax = 0.0
        np = pg.core.normals[p]                    # (a layer particle takes the normal of its largest ghost face below)
        for k in rng[p]
            F, Fg, w_k, j = pair_flux(muscl, eq, pg, Y, strategy, p, k)
            div += contract(w_k, F - Fp)
            S = 2 * V[p] * w_k
            if isb[j]
                # the flux through the wall: the face vector along the wall's normal (its tangential part carries the
                # transport along the wall, which cancels between neighbours and is not the wall's)
                n = pg.core.normals[j]
                rp += mass(eq, contract(cl.normal ? sum(S .* n) * n : S, F))
                Gp -= 2 * contract(w_k, Fg)
                sum(abs2, S) > Smax && (Smax = sum(abs2, S); np = n)
            else
                kji = HCC._reverse_slot(idx, rng, j, p)
                kji == 0 && continue
                # the pair's defect S_pj + S_jp = 2 (V_p − V_j) c̄ + 2 (V_p + V_j) s with the antisymmetric and the symmetric
                # part of the two weights, c̄ = ½ (c_pj − c_jp), s = ½ (c_pj + c_jp): the first is the wall's (the volumes
                # vary next to it), the second the cloud's (zero on a lattice, noise on a jittered cloud, as in the bulk)
                cjp = muscl.dweights[kji]
                d = cl.defect === :full ? S + 2 * V[j] * cjp :
                    cl.defect === :vol  ? (V[p] - V[j]) * (w_k - cjp) : zero(S)
                σ = band[j] ? 0.5 : 1.0
                for a in 1:DD, b in 1:DD                  # (the tensor Σ d ⊗ mass(F), contracted with the normal after the loop)
                    Tacc[a, b] += σ * d[a] * mass(eq, F[b])
                end
            end
        end
        # the pair defects: (n ⋅ d)(n ⋅ F) with the particle's wall normal, or d ⋅ F
        rp += (cl.normal && all(isfinite, np)) ? sum(np[a] * Tacc[a, b] * np[b] for a in 1:DD, b in 1:DD) : sum(Tacc[a, a] for a in 1:DD)
        r[p] = rp; G[p] = Gp; e[p] = V[p] * mass(eq, Gp)
        # the host's divergence against the kernel's (no explicit sources here)
        d = norm(2 * div + K[p]) / max(norm(K[p]), 1e-300)
        d > cl.check && (cl.check = d)
    end
    # a band particle outside the layer hands its residual to the layer particles of its stencil first (by their inflow):
    # they are the ones far from the wall, and spreading over them alone divides by almost nothing
    r2 = copy(r)
    for q in 1:N
        (band[q] && !layer[q]) || continue
        z = sum(e[idx[k]] for k in rng[q] if layer[idx[k]]; init = 0.0)
        r2[q] = 0.0
        if z > 0
            for k in rng[q]
                p = idx[k]
                layer[p] && (r2[p] += r[q] * e[p] / z)
            end
        else
            cl.capped += abs(r[q])
        end
    end
    Z = zeros(N)
    for q in 1:N
        layer[q] || continue
        Z[q] = e[q] + sum(e[idx[k]] for k in rng[q] if layer[idx[k]]; init = 0.0)
    end
    cl.leak = sum(r)
    μmax = 0.0; lost = 0.0; applied = 0.0
    noinflow = sum(r2[q] for q in 1:N if layer[q] && !(Z[q] > 0); init = 0.0)
    for p in 1:N
        layer[p] || continue
        μ = 0.0
        for q in Iterators.flatten(((p,), (idx[k] for k in rng[p])))
            layer[q] || continue
            if cl.mode === :self
                q == p && e[p] > 0 && (μ += r2[p] / e[p])
            elseif Z[q] > 0
                μ += r2[q] / Z[q]
            end
        end
        μc = clamp(μ, -cl.cap, cl.cap)
        lost += (μ - μc) * e[p]
        abs(μ) > μmax && (μmax = abs(μ))
        cl.nμ += 1; cl.sμ += abs(μ); abs(μ) > cl.cap && (cl.ncap += 1)
        K[p] += μc * G[p]
        applied += μc * e[p]
    end
    after = sum(V[p] * mass(eq, K[p]) for p in 1:N if !isb[p])
    cl.led .+= (before, sum(r), applied, noinflow, after, abs(before + sum(r)))
    cl.maxrel = max(cl.maxrel, μmax)
    cl.capped += abs(lost)
    cl.rate = sum(V[p] * mass(eq, K[p]) for p in 1:N if !isb[p])
    cl.bulk = sum(V[p] * mass(eq, K[p]) for p in 1:N if !isb[p] && !layer[p]; init = 0.0)
    return nothing
end

const BCD = Dict{Int, AbstractBoundaryCondition}
