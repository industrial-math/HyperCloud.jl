# WORK IN PROGRESS (2026-12-05), not part of the package: a host-side prototype of a mass-conserving diffuse wall, in the
# standard pipeline, for a single BGK gas. It needs the lab hook `HyperCloudCore._RHS_LAB` (a host pass after the flux
# pass of `compute_explicit_rhs!`), which exists only on HyperCloudCore's branch `claude/conservative-wall`.
#
# The scheme's mass budget, with the face vectors S_ij = 2 V_i c_ij (zero-sum weights, V_ghost = 0), is exact:
#     dM/dt = −Σ_i Σ_{ghost g} S_ig ⋅ F*_ig  −  Σ_{pairs of interior particles} (S_ij + S_ji) ⋅ F*_ij
# (checked: the host's divergence equals the kernel's to 4e-15). Two things leak, and each has its own remedy:
#
# 1. The ghost pairs (`corner = :all`). A ghost carries the state of one face: the mirror image across it, with the
#    wall's emission balanced along its normal at its wall point. The scheme's flux through a pair uses the pair's own
#    direction and weight, and next to a corner the ghost is also the neighbour of particles on another face's side: 86 %
#    of the scheme's mass rate on the orifice vessel goes through the 3.8 % of the ghost pairs whose connecting line
#    crosses another face than the ghost's. Every ghost pair is closed by itself instead: its ghost side is the wall's
#    Maxwellian with the density that returns what the particle's side sends through this pair,
#        c ⋅ F*(f_ij, 0) + λ c ⋅ F*(0, M_w) = 0   (mass),
#    a wall face of its own. The ghost's state then enters the fluxes no more, only the gradients of its neighbours.
#    (`corner = :pair` closes only the mismatched pairs; `first = true` takes the particle's own state for f_ij, which makes
#    the outgoing flux a function of per-particle half-range fluxes: what a block pipeline can reduce.)
# 2. The pair defects of the interior pairs (`closure = true`). They live where the volumes vary, which is next to the
#    walls (MLS volumes: the first three or four rows). Their sum over the band (interior particles with a layer particle
#    in the stencil; layer: with a ghost in the stencil) is handed back by scaling what the wall emits into a layer
#    particle, G_p = Σ_g of the emitted part of its closed pairs, by 1 + μ_p:
#        r_q = mass[ Σ_j σ (S_qj + S_jq) ⋅ F*_qj ]  (σ = ½ inside the band, 1 at its edge),   e_p = V_p mass(G_p),
#        μ_p = Σ_{layer q in the stencil of p, and p} r_q / Z_q,   Z_q = Σ_{layer p' in the stencil of q, and q} e_p',
#    after the band particles outside the layer have handed their residual to the layer particles of their stencil.
#    (With `corner = :off` or `:pair` the ghost pairs that are not closed are part of r_q, along the wall normal for
#    `normal = true`: the first form of the prototype. It needed large factors and was not robust.)
# The volumes have to be a quadrature: `:Grid_volumes => :mls`. The default Shepard volumes give a particle on a wall a
# whole cell, and what is conserved with them is not the mass (1-D: the trapezoid mass changes by +4.4e-3 at N = 50
# while Σ V n is constant).
#
# Measured (tube.jl, box2d.jl; MLS volumes; "now" = corner = :all with the scaling):
#   1-D tube between a cold and a hot diffuse wall (MUSCL2, ARS222, no limiter), mass change by the trapezoid rule at
#   N = 50 / 100 / 200 / 400: +6.97e-3 / +3.60e-3 / +1.89e-3 / +9.8e-4 before; now −7.3e-5 / −2.2e-5 / −6.3e-6 / −1.8e-6
#   (second order), Σ V n of the run constant to 6e-13. The temperature at the hot wall, 1.823 / 1.850 / 1.869 / 1.881
#   before, is 1.848 / 1.866 / 1.878 / 1.887 now and 1.861 / 1.874 / 1.883 / 1.889 with `first = true` (all towards about
#   1.905). Closing the pairs without the scaling leaves +4.1e-3 / … / +5.3e-4 (first order).
#   2-D orifice vessel, closed, single gas, dx = 1/55, 8² velocities, VK limiter; content change, and what is left in the
#   left chamber:
#     jittered 83 × 55:  −2.01 % (0.928)  →  −0.014 % (0.958)       jittered 82 × 55:  +2.82 % (0.951)  →  +0.016 % (0.955)
#     lattice 83 × 55:   −1.74 % (0.922)  →  +0.010 % (0.953)       lattice 82 × 55:   +1.46 % (0.936)  →  +0.003 % (0.952)
#   with `first = true` −0.013 % (0.959) and +0.016 % (0.956); with Shepard volumes, in their measure, −0.044 % and +0.031 %.
#   The factors μ: 0.05 on average, 0.8 to 1.2 at most, no cap needed. The hot spots of the present wall (largest
#   temperature 2.9 to 3.2 where the density is above 1e-3) are gone (1.83 to 1.87). Closing the pairs without the scaling:
#   −1.24 % / −0.40 % on the jittered clouds, −1.43 % / −1.44 % on the lattices; closing only the mismatched pairs, without
#   the scaling: −0.05 % / +0.54 %.
#   With MOOD (`:K`, EPD1, no limiter; 2652 partial passes) on the jittered 83 × 55 cloud: −0.55 % (0.940, largest
#   temperature 2.83) → −0.02 % (0.957, 1.80). The lab pass is not exact there: a particle MOOD lowered takes the weights of
#   a lower-degree fit in the kernel, the lab pass the cached ones.
#   Without a limiter and without a criterion, and with the admissibility check alone, this single-gas vessel goes
#   non-finite with and without the fix; so does `:K` with a share at boundaries (`:MOOD_relative_wall`, HyperCloudCore's
#   branch `claude/mood-walls`, merged into the lab branch) at 8² and at 12² velocities. Whether such a criterion is safe
#   on this wall has to be seen on the mixture.
#   Three clouds at dx = 1/60, (89, 60) / (90, 60) / (91, 60): −2.73 % (0.929) / +0.71 % (0.962) / +2.12 % (0.974) before,
#   +0.011 % (0.959) / +0.008 % (0.973) / +0.015 % (0.973) now: the content is the wall's no more, the drain still depends
#   on how the cloud meets an opening of six particles.
#   1-D with the VK limiter: −6.7e-5 / −2.0e-5 / −6.0e-6 / −1.7e-6; with the first-order scheme −6.0e-5 / … / −1.4e-6.
#   A gas at rest at the wall temperature stays at rest (2-D vessel: content change 0, factors 1e-17).
#
#   julia -t 2 --project=<env> benchmark/wall_closure/tube.jl none 2 mls all false
#   julia -t 6 --project=<env> benchmark/wall_closure/box2d.jl 83 55 corner=:all normal=false
using HyperCloud, StaticArrays, Printf, LinearAlgebra
const HC = HyperCloud
const HCC = HyperCloud.HyperCloudCore

Base.@kwdef mutable struct Closure
    closure::Bool   = true      # the smoothed scaling of the wall's inflow
    corner::Symbol  = :off      # ghost pairs closed by themselves: :off, :measure, :pair (those whose connecting line crosses another face than the ghost's), :all
    cap::Float64    = 2.0       # the largest |μ| applied
    defect::Symbol  = :full     # the pair defects of the interior in the residual: :full, :vol (the volume part), :none
    normal::Bool    = true      # only the flux along the wall normal counts in the residual
    first::Bool     = false     # the particle's side of a closed pair at first order
    # --- what a run reports
    calls::Int      = 0
    check::Float64  = 0.0       # largest relative difference between the host's divergence and the kernel's
    V::Vector{Float64} = Float64[]
    M0::Float64     = NaN       # Σ V mass(Y) at the first call and at the last one (stage states)
    M::Float64      = NaN
    tlast::Float64  = NaN
    rate::Float64   = NaN       # Σ V K_mass after the pass, last call
    mumax::Float64  = 0.0
    nmu::Int        = 0
    smu::Float64    = 0.0
    ncap::Int       = 0
    # ledger, summed over the calls: mass rate before; through the mismatched pairs before; what the corner pass changed;
    # Σ r of the band; applied by the scaling; residual without an inflow to scale; cut by the cap; mass rate after
    led::Vector{Float64} = zeros(8)
    wrong::Vector{Bool}  = Bool[]          # per neighbour slot: a mismatched ghost pair (static cloud: classified once)
    nwrong::Int     = 0
    nghost::Int     = 0
    nfallback::Int  = 0
    corr::Dict{UInt, Any} = Dict{UInt, Any}()   # per right-hand-side array: what the last pass added to it (for MOOD's partial passes)
    npartial::Int   = 0
end

mass(eq, U) = HC.moments(eq, U)[1]
contract(S, F) = sum(S[d] * F[d] for d in eachindex(S))

# The pair of `i` with its slot `k`, as `_flux_loop` forms it: the two interface states, the weight, the sorting
# direction and a function for the numerical flux of any two interface states of this pair (the flux is linear in them)
function pair(muscl::HCC.MUSCL{D, M, T, B, MAXO}, eq, pg, U, strategy, i, k) where {D, M, T, B, MAXO}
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
    return (; fij, fji, w = w_k, j, dir)
end
function numflux(muscl, eq, a, b, dir)
    fL, fR, FL, FR = HCC.sort_flux(a, b, HCC.flux(eq, a), HCC.flux(eq, b), dir)
    return muscl.flux(fL, fR, FL, FR, eq)
end

# The unit-density Maxwellian of a wall at rest with the temperature θw
function wall_maxwellian(eq::HC.BGKEquation{D, M, T}, θw) where {D, M, T}
    Uw = SVector{D + 2, T}(one(T), ntuple(_ -> zero(T), D)..., T(0.5) * (T(D) + eq.K) * θw)
    return first(HC.equilibrium(eq, Uw))
end

# Which ghost pairs cross another face than the one the ghost mirrors: the surface point of the connecting line (bisection
# on the signed distance of the region) and the normal of the face there, against the ghost's own normal
function classify!(cl::Closure, pg)
    shape = pg.geometry.shape
    N = pg.meta.N; idx = pg.neighbor.indices; rng = pg.neighbor.ranges; isb = pg.core.is_boundary
    dist = HCC.get_distances(pg)
    cl.wrong = fill(false, length(idx)); cl.nwrong = 0; cl.nghost = 0
    for p in 1:N
        isb[p] && continue
        xp = pg.core.positions[p]
        for k in rng[p]
            g = idx[k]
            isb[g] || continue
            cl.nghost += 1
            d = dist[k]
            a, b = 0.0, 1.0
            for _ in 1:40
                m = (a + b) / 2
                HCC.signed_distance(shape, xp + m * d) < 0 ? (a = m) : (b = m)
            end
            nc = HCC._probe(shape, xp + min(b + 1e-3, 1.0) * d)[5]        # the normal of the face just behind the crossing
            if sum(nc .* pg.core.normals[g]) < 0.7
                cl.wrong[k] = true; cl.nwrong += 1
            end
        end
    end
    return nothing
end

# The pass after a full flux pass.
#
# Corner pairs (`corner = :pair`). A ghost carries the state of one face: the mirror image across it, with the wall's
# emission along its normal. Next to a corner it is also the neighbour of particles on the other face's side, and for
# such a pair, whose connecting line crosses another face than the ghost's, that state means nothing: the pair
# exchanges mass between the two sides of the corner through the solid. Such a pair is closed by itself: the ghost
# side is the wall's Maxwellian with the density that returns what the particle's side sends through this pair,
#     c ⋅ F*(f_ij, 0) + λ c ⋅ F*(0, M_w) = 0   (mass),
# and the pair takes no part in the closure below.
#
# The closure. Residual of a band particle q (an interior particle with a layer particle in its stencil, a layer particle
# being one with a ghost in its stencil), with the face vectors S = 2 V c:
#     r_q = mass[ Σ_g (S_qg⋅n)(n⋅F*_qg) + Σ_{interior j} σ ((S_qj + S_jq)⋅n)(n⋅F*_qj) ],   σ = ½ inside the band, 1 at its edge
# What a layer particle p receives through its ghost pairs, G_p = −2 Σ_g c_pg ⋅ F*_pg[ghost side], e_p = V_p mass(G_p), is
# scaled by 1 + μ_p, μ_p = Σ_{layer q in the stencil of p, and p} r_q / Z_q, Z_q = Σ_{layer p' in the stencil of q, and q} e_p',
# after the band particles outside the layer have handed their residual to the layer particles of their stencil.
function closure!(cl::Closure, bcs, ts, eq, pg, K, Y, t, full)
    cl.calls += 1
    N = pg.meta.N; isb = pg.core.is_boundary; V = pg.core.volumes
    # A partial pass (MOOD lowered orders and the kernel recomputed the fluxes of the `dirty` particles of this stage's
    # right-hand side): the others still hold what the last pass added, which is taken out again; then the pass is
    # redone for all of the band, as after a full pass.
    key = objectid(K)
    if !full
        cl.npartial += 1
        old = get(cl.corr, key, nothing)
        if old !== nothing
            dirty = ts.work.dirty
            for p in 1:N
                (isb[p] || dirty[p]) || (K[p] -= old[p])
            end
        end
    end
    isempty(cl.V) && (cl.V = Float64.(V[1:N]))
    total(A, f) = sum(V[p] * mass(eq, A[p]) for p in 1:N if !isb[p] && f(p))
    cl.M = total(Y, _ -> true); cl.tlast = t
    isnan(cl.M0) && (cl.M0 = cl.M)
    before = total(K, _ -> true)
    if !cl.closure && cl.corner === :off
        cl.rate = before; cl.led[1] += before; cl.led[8] += before
        return nothing
    end
    added = fill(zero(Y[1]), N)
    muscl = ts.divergence_interpolator
    idx = pg.neighbor.indices; rng = pg.neighbor.ranges; strategy = ts.mood.strategy
    cl.corner !== :off && isempty(cl.wrong) && classify!(cl, pg)
    wrong = cl.wrong
    layer = [!isb[p] && any(isb[idx[k]] for k in rng[p]) for p in 1:N]
    band  = [!isb[p] && (layer[p] || any(layer[idx[k]] for k in rng[p])) for p in 1:N]
    r = zeros(N); e = zeros(N); G = fill(zero(Y[1]), N); dK = fill(zero(Y[1]), N)
    wrongflux = zeros(N); fallback = zeros(Int, N); chk = zeros(N)
    Mw = Dict(tag => wall_maxwellian(eq, bc.op.temperature) for (tag, bc) in bcs if hasproperty(bc, :op) && bc.op isa HC.DiffuseWall)
    Threads.@threads for p in 1:N
        band[p] || continue
        Fp = HCC.flux(eq, Y[p]); div = zero(Y[p]); rp = 0.0; Gp = zero(Y[p]); z = zero(Y[p])
        DD = length(pg.core.normals[p]); Tacc = zeros(DD, DD); Smax = 0.0
        np = pg.core.normals[p]                    # (a layer particle takes the normal of its largest ghost face below)
        for k in rng[p]
            pr = pair(muscl, eq, pg, Y, strategy, p, k)
            j = pr.j; w_k = pr.w
            F = numflux(muscl, eq, pr.fij, pr.fji, pr.dir)
            div += contract(w_k, F - Fp)
            S = 2 * V[p] * w_k
            if isb[j] && cl.corner !== :off
                wrong[k] && (wrongflux[p] += mass(eq, contract(S, F)))
                if cl.corner === :all || (cl.corner === :pair && wrong[k])
                    Fout = numflux(muscl, eq, cl.first ? Y[p] : pr.fij, z, pr.dir)     # (`first`: the particle's side of a closed pair is its own state)
                    Fin  = numflux(muscl, eq, z, Mw[pg.core.tags[j]], pr.dir)
                    a = mass(eq, contract(w_k, Fout)); b = mass(eq, contract(w_k, Fin))
                    if a > 0 && b < 0
                        Fnew = Fout - (a / b) * Fin
                        Gp += 2 * (a / b) * contract(w_k, Fin)       # (what the pair's wall emits into the particle: scaled by the closure)
                    else
                        fallback[p] += 1; Fnew = Fp                  # (no exchange where the weights give no outflow)
                    end
                    dK[p] -= 2 * contract(w_k, Fnew - F)
                    continue                       # closed by itself: no residual
                end
            end
            if isb[j]
                # the flux through the wall: the face vector along the wall's normal (its tangential part carries the
                # transport along the wall, which cancels between neighbours and is not the wall's)
                n = pg.core.normals[j]
                rp += mass(eq, contract(cl.normal ? sum(S .* n) * n : S, F))
                Gp -= 2 * contract(w_k, numflux(muscl, eq, z, pr.fji, pr.dir))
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
        chk[p] = norm(2 * div + K[p]) / max(norm(K[p]), 1e-300)      # the host's divergence against the kernel's
    end
    cl.check = max(cl.check, maximum(chk)); cl.nfallback += sum(fallback)
    cornered = 0.0
    if cl.corner === :pair || cl.corner === :all
        for p in 1:N
            band[p] || continue
            K[p] += dK[p]; added[p] += dK[p]; cornered += V[p] * mass(eq, dK[p])
        end
    end
    applied = 0.0; noinflow = 0.0; lost = 0.0
    if cl.closure
        # a band particle outside the layer hands its residual to the layer particles of its stencil first (by their inflow):
        # they are the ones far from the wall, and spreading over them alone divides by almost nothing
        r2 = copy(r)
        for q in 1:N
            (band[q] && !layer[q]) || continue
            zq = sum(e[idx[k]] for k in rng[q] if layer[idx[k]]; init = 0.0)
            r2[q] = 0.0
            if zq > 0
                for k in rng[q]
                    p = idx[k]
                    layer[p] && (r2[p] += r[q] * e[p] / zq)
                end
            else
                noinflow += r[q]
            end
        end
        Z = zeros(N)
        for q in 1:N
            layer[q] || continue
            Z[q] = e[q] + sum(e[idx[k]] for k in rng[q] if layer[idx[k]]; init = 0.0)
        end
        noinflow += sum(r2[q] for q in 1:N if layer[q] && !(Z[q] > 0); init = 0.0)
        for p in 1:N
            layer[p] || continue
            μ = 0.0
            for q in Iterators.flatten(((p,), (idx[k] for k in rng[p])))
                (layer[q] && Z[q] > 0) && (μ += r2[q] / Z[q])
            end
            μc = clamp(μ, -cl.cap, cl.cap)
            lost += (μ - μc) * e[p]
            cl.mumax = max(cl.mumax, abs(μ)); cl.nmu += 1; cl.smu += abs(μ); abs(μ) > cl.cap && (cl.ncap += 1)
            K[p] += μc * G[p]; added[p] += μc * G[p]
            applied += μc * e[p]
        end
    end
    cl.corr[key] = added
    after = total(K, _ -> true)
    cl.led .+= (before, -sum(wrongflux), cornered, -sum(r), applied, -noinflow, -lost, after)
    cl.rate = after
    return nothing
end

function report(cl::Closure)
    @printf("  host against kernel divergence %.1e; ghost pairs %d, mismatched %d (%.1f %%), without an outflow %d per call; %d of %d calls partial (MOOD)\n", cl.check, cl.nghost, cl.nwrong,
            100 * cl.nwrong / max(cl.nghost, 1), cl.calls == 0 ? 0 : round(Int, cl.nfallback / cl.calls), cl.npartial, cl.calls)
    @printf("  factors: mean |μ| %.2e, largest %.2e, %d of %d cut by the cap (%.1f)\n", cl.smu / max(cl.nmu, 1), cl.mumax, cl.ncap, cl.nmu, cl.cap)
    l = cl.led
    @printf("  ledger (mass rates, Σ over %d calls): before %+.3e | through mismatched pairs %+.3e, changed by the corner pass %+.3e | band residual %+.3e, applied %+.3e, no inflow %+.3e, cut %+.3e | after %+.3e\n",
            cl.calls, l...)
end

const BCD = Dict{Int, AbstractBoundaryCondition}
