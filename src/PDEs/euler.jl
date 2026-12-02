export EulerEquation

"""
    EulerEquation{D, M, T, R} <: HyperbolicPDE{D, M, T}

Implements the compressible Euler equations for ideal gases. 

# Fields
- `gamma::T`: The specific heat ratio of the gas.
- `rep::R`: The equation representation (e.g., `Conservative` or `NCRepresentation`).

# Constructors
- `EulerEquation(::Val{D}, ::Type{T}, gamma::T = T(1.4), rep::R = Conservative())`: Automatically configures the system for spatial dimension `D` and sets the state vector length to `M = D + 2`.
"""
struct EulerEquation{D, M, T, R} <: HyperbolicPDE{D, M, T}
    gamma::T
    rep::R
end

function EulerEquation(::Val{D}, ::Type{T}, gamma::T = T(1.4), rep::R = Conservative()) where {D, T, R <: EquationRepresentation}
    return EulerEquation{D, D + 2, T, R}(gamma, rep)
end

@inline function prim2cons(eq::EulerEquation{D, M, T}, V::State{M, T}) where {D, M, T}
    rho = V[1]
    u = Space{D, T}(ntuple(d -> V[1+d], Val(D))) 
    p = V[M]
    
    m = rho .* u
    E = p / (eq.gamma - T(1)) + T(0.5) * rho * sum(abs2, u) 
    
    return State{M, T}(rho, m..., E)
end

# Positivity floor of density and pressure, the same everywhere (fluxes, primitive variables, wave speeds, fluid
# velocity): `cons2prim` used 1e-7 while the eigenvalues used 1e-9, so the flux and its CFL bound saw different
# states near vacuum.
@inline _euler_floor(::Type{T}) where {T} = T(1e-9)

@inline function cons2prim(eq::EulerEquation{D, M, T}, U::State{M, T}) where {D, M, T}
    rho = max(U[1], _euler_floor(T))
    m = Space{D, T}(ntuple(d -> U[1+d], Val(D)))
    E = U[M]
    
    u = m ./ rho
    p = (eq.gamma - T(1)) * (E - T(0.5) * sum(abs2, m) / rho)
    
    return State{M, T}(rho, u..., max(p, _euler_floor(T)))
end

@inline function flux(eq::EulerEquation{D, M, T, <:Conservative}, U::State{M, T}) where {D, M, T}
    V = cons2prim(eq, U)
    rho = V[1]
    u = Space{D, T}(ntuple(d -> V[1+d], Val(D)))
    p = V[M]
    E = U[M]
    
    return Flux{D, M, T}(ntuple(Val(D)) do d
        ud = u[d]
        mass_flux = rho * ud
        mom_flux = ntuple(i -> rho * u[i] * ud + (i == d ? p : zero(T)), Val(D))
        energy_flux = ud * (E + p)
        
        State{M, T}(mass_flux, mom_flux..., energy_flux)
    end)
end

"Admissible conservative Euler state (MOOD PAD): finite, positive density and pressure."
@inline function is_admissible(eq::EulerEquation{D, M, T, <:Conservative}, U::State{M, T}) where {D, M, T}
    all(isfinite, U) || return false
    rho = U[1]
    rho > zero(T) || return false
    m_sq = sum(abs2, ntuple(i -> U[1+i], Val(D)))
    return (eq.gamma - one(T)) * (U[M] - T(0.5) * m_sq / rho) > zero(T)
end

"""
    nonadvective_rate(eq::EulerEquation, U, G) -> State

What the Euler equations do to the conserved state besides transporting it with the flow, `DU/Dt = −N` along a particle
path: the compression and the pressure terms

    N_ρ = ρ div u,    N_m = m div u + ∇p,    N_E = (E + p) div u + u·∇p,

as magnitudes term by term, from the gradient `G` of the conserved state (`G[d] = ∂U/∂x_d`):
`div u = Σ_d (∂_d m_d − u_d ∂_d ρ) / ρ` and `∂_d p = (γ − 1) (∂_d E − u·∂_d m + |u|² ∂_d ρ / 2)`. These combinations are
linear in the gradients of the state, so they vanish to round-off at a contact discontinuity (uniform `u` and `p`),
whatever the density does there and whatever gradient operator produced `G`. In a shear flow they vanish with the exact
gradient only: with the gradients of a particle cloud they are the truncation error of `div u`, which at a sharp slip
line is of the order of the velocity jump over the spacing. `MOODu3` relaxes the discrete maximum principle by `Δt N`
where the state is smooth: the size of the truncation error of `div u` in smooth incompressible flow, the rate at which
the pressure drives a smooth extremum, and nothing at a contact.
"""
@inline function HyperCloudCore.nonadvective_rate(eq::EulerEquation{D, M, T, <:Conservative}, U::State{M, T}, G) where {D, M, T}
    rho  = max(U[1], _euler_floor(T))
    usq  = _euler_speed_sq(U, rho, Val(D))
    divu = _euler_divergence(U, G, rho, Val(D))
    ugp  = _euler_u_grad_p(eq, U, G, rho, usq, Val(D))
    p    = (eq.gamma - one(T)) * (U[M] - T(0.5) * rho * usq)
    # (every captured value is assigned once: a kernel body must not box; inlined, so that the equation is not copied
    # per component on a device)
    return State{M, T}(ntuple(Val(M)) do m
        @inline
        m == 1 ? rho * abs(divu) :
        m == M ? abs((U[M] + p) * divu) + abs(ugp) :
                 abs(U[m] * divu) + abs(_euler_pressure_gradient(eq, U, @inbounds(G[m - 1]), rho, usq))
    end)
end
@inline function _euler_speed_sq(U::State{M, T}, rho::T, ::Val{D}) where {M, T, D}
    s = zero(T)
    for d in 1:D
        s += (U[1 + d] / rho)^2
    end
    return s
end
@inline function _euler_divergence(U::State{M, T}, G, rho::T, ::Val{D}) where {M, T, D}
    s = zero(T)
    @inbounds for d in 1:D
        s += (G[d][1 + d] - U[1 + d] / rho * G[d][1]) / rho
    end
    return s
end
@inline function _euler_u_grad_p(eq::EulerEquation{D, M, T}, U::State{M, T}, G, rho::T, usq::T, ::Val{D}) where {D, M, T}
    s = zero(T)
    @inbounds for d in 1:D
        s += U[1 + d] / rho * _euler_pressure_gradient(eq, U, G[d], rho, usq)
    end
    return s
end
# ∂p along one axis from the derivative `g` of the conserved state along it
@inline function _euler_pressure_gradient(eq::EulerEquation{D, M, T}, U::State{M, T}, g, rho::T, usq::T) where {D, M, T}
    s = g[M] + T(0.5) * usq * g[1]
    @inbounds for k in 1:D
        s -= U[1 + k] / rho * g[1 + k]
    end
    return (eq.gamma - one(T)) * s
end

"""
    state_scale(eq::EulerEquation, U) -> State

The scales of the conserved Euler state: `ρ`, `E`, and for every momentum component `sqrt(2ρE)`, the largest momentum
a state of that density and energy can hold (a fluid at rest has a momentum scale as well, and the scale doesn't depend
on the orientation of the axes).
"""
@inline function HyperCloudCore.state_scale(eq::EulerEquation{D, M, T, <:Conservative}, U::State{M, T}) where {D, M, T}
    rho, E = abs(U[1]), abs(U[M])
    ms = sqrt(2 * rho * E)
    return State{M, T}(ntuple(m -> m == 1 ? rho : m == M ? E : ms, Val(M)))
end

"""
    specific_entropy(eq::EulerEquation, U) -> T

`log(p / ρ^γ)` of the conserved state `U`: the specific entropy of the ideal gas up to a factor and a constant, the
quantity of the minimum principle of the Euler equations (`NaN` for a state without positive density and pressure).
Read by HyperCloudCore's `MOODsmin` (`:MOOD_criterion => :SMIN`), whose tolerance is in its units.
"""
@inline function HyperCloudCore.specific_entropy(eq::EulerEquation{D, M, T, <:Conservative}, U::State{M, T}) where {D, M, T}
    rho = U[1]
    rho > zero(T) || return T(NaN)
    p = (eq.gamma - one(T)) * (U[M] - T(0.5) * rho * _euler_speed_sq(U, rho, Val(D)))
    p > zero(T) || return T(NaN)
    return log(p) - eq.gamma * log(rho)
end

"""
    entropy_density(eq::EulerEquation, U) -> T

`−ρ log(p / ((γ − 1) ρ^γ))` of the conserved state `U`: the entropy per volume of the entropy-production indicator of
eMOOD (Umiński, Tsoutsanis, Sheikh Al-Shabab, Dawes, arXiv:2610.20133, eq. 13), `NaN` for a state without positive
density and pressure. Read by HyperCloudCore's `MOODsprod` (`:MOOD_criterion => :SPROD`); its threshold `:MOOD_beta`
is in these units (times a length with the default scaling).
"""
@inline function HyperCloudCore.entropy_density(eq::EulerEquation{D, M, T, <:Conservative}, U::State{M, T}) where {D, M, T}
    rho = U[1]
    rho > zero(T) || return T(NaN)
    p = (eq.gamma - one(T)) * (U[M] - T(0.5) * rho * _euler_speed_sq(U, rho, Val(D)))
    p > zero(T) || return T(NaN)
    return -rho * (log(p / (eq.gamma - one(T))) - eq.gamma * log(rho))
end
HyperCloudCore.has_entropy(::EulerEquation{D, M, T, <:Conservative}) where {D, M, T} = true

"""
    shock_sensor(eq::EulerEquation, U, G) -> (div_u, grad_p)

`(div u, Σ_d |∂_d p| / p)` of the conserved state `U` from its gradient `G` (`G[d] = ∂U/∂x_d`): the divergence of the
velocity and the normalised pressure gradient of GP-MOOD's compressibility–shock detection (Bourgeois, Lee,
arXiv:2110.08683, section 3.4), a rate and an inverse length in the units of the run. `div u` and `∂_d p` are the
combinations of [`nonadvective_rate`](@ref), linear in the gradients of the state: at a contact discontinuity both
are zero to round-off. Read by HyperCloudCore's `ShockOnly` (`:MOOD_shock_only => true`), which asks its criterion
where `div_u < −σ_v` or `grad_p > σ_p`.
"""
@inline function HyperCloudCore.shock_sensor(eq::EulerEquation{D, M, T, <:Conservative}, U::State{M, T}, G) where {D, M, T}
    rho = max(U[1], _euler_floor(T))
    usq = _euler_speed_sq(U, rho, Val(D))
    p   = max((eq.gamma - one(T)) * (U[M] - T(0.5) * rho * usq), _euler_floor(T))
    gp  = zero(T)
    @inbounds for d in 1:D
        gp += abs(_euler_pressure_gradient(eq, U, G[d], rho, usq))
    end
    return (_euler_divergence(U, G, rho, Val(D)), gp / p)
end
HyperCloudCore.has_shock_sensor(::EulerEquation{D, M, T, <:Conservative}) where {D, M, T} = true

@inline function max_eigenvalue(eq::EulerEquation{D, M, T, <:Conservative}, U::State{M, T}, d::Int) where {D, M, T}
    rho = max(U[1], _euler_floor(T))
    m_d = U[1+d]
    E = U[M]
    
    m_sq = sum(abs2, ntuple(i -> U[1+i], Val(D)))
    p = max((eq.gamma - one(T)) * (E - T(0.5) * m_sq / rho), _euler_floor(T))
    c = sqrt(eq.gamma * p / rho)
    
    return abs(m_d / rho) + c
end

@inline function max_eigenvalue(eq::EulerEquation{D, M, T, <:NCRepresentation}, V::State{M, T}, d::Int) where {D, M, T}
    rho = max(V[1], _euler_floor(T))
    u_d = V[1+d]
    p = max(V[M], _euler_floor(T))
    
    c = sqrt(eq.gamma * p / rho)
    
    return abs(u_d) + c
end

# Moving grids: material velocity and exact relative wave speed |u_d − w| + c
@inline function fluid_velocity(eq::EulerEquation{D, M, T, <:Conservative}, U::State{M, T}) where {D, M, T}
    rho = max(U[1], _euler_floor(T))
    return Space{D, T}(ntuple(d -> U[1+d] / rho, Val(D)))
end
@inline fluid_velocity(eq::EulerEquation{D, M, T, <:NCRepresentation}, V::State{M, T}) where {D, M, T} =
    Space{D, T}(ntuple(d -> V[1+d], Val(D)))

@inline function max_eigenvalue(eq::EulerEquation{D, M, T, <:Conservative}, U::State{M, T}, d::Int, shift::Real) where {D, M, T}
    rho = max(U[1], _euler_floor(T))
    m_sq = sum(abs2, ntuple(i -> U[1+i], Val(D)))
    p = max((eq.gamma - one(T)) * (U[M] - T(0.5) * m_sq / rho), _euler_floor(T))
    return abs(U[1+d] / rho - T(shift)) + sqrt(eq.gamma * p / rho)
end
@inline function max_eigenvalue(eq::EulerEquation{D, M, T, <:NCRepresentation}, V::State{M, T}, d::Int, shift::Real) where {D, M, T}
    rho = max(V[1], _euler_floor(T)); p = max(V[M], _euler_floor(T))
    return abs(V[1+d] - T(shift)) + sqrt(eq.gamma * p / rho)
end

# =========================================================================
# EULER ANALYTIC CLOSURES
# =========================================================================

function analytic_closure(eq::EulerEquation{1, M, T}, ic::Riemann, geom::GeometricDomain) where {M, T}
    gamma = eq.gamma
    
    rho_L, m_L, E_L = ic.uL
    rho_R, m_R, E_R = ic.uR
    x0 = ic.p0[1]

    # `uL` lies on the side where (x - x0) * n < 0. If n points in -x, solve the problem in
    # the mirrored frame x' = σ (x - x0), where velocities also change sign (u' = σ u),
    # and map the momentum back at the end.
    σ = ic.n[1] < 0 ? -one(T) : one(T)

    u_L = σ * m_L / rho_L
    p_L = (gamma - one(T)) * (E_L - T(0.5) * rho_L * u_L^2)
    u_R = σ * m_R / rho_R
    p_R = (gamma - one(T)) * (E_R - T(0.5) * rho_R * u_R^2)
    
    c_L = sqrt(gamma * p_L / rho_L)
    c_R = sqrt(gamma * p_R / rho_R)
    
    # Pressure positivity condition (Toro, Sec. 4.6): if the outer states separate faster than the two
    # rarefactions can fill, i.e. 2 (c_L + c_R) / (γ - 1) ≤ u_R - u_L, a vacuum (ρ = p = 0) opens between the
    # rarefaction tails u_L + 2 c_L / (γ - 1) and u_R - 2 c_R / (γ - 1); there is no star region.
    vacuum = T(2) * (c_L + c_R) / (gamma - one(T)) <= u_R - u_L
    S_vac_L = u_L + T(2) * c_L / (gamma - one(T))
    S_vac_R = u_R - T(2) * c_R / (gamma - one(T))

    # Pre-calculate exact p_star and u_star
    function pressure_func(p_star_guess::T)
        f_L = p_star_guess > p_L ? (p_star_guess - p_L) * sqrt((T(2.0) / ((gamma + one(T)) * rho_L)) / (p_star_guess + p_L * (gamma - one(T)) / (gamma + one(T)))) : (T(2.0) * c_L / (gamma - one(T))) * ((p_star_guess / p_L)^((gamma - one(T)) / (T(2.0) * gamma)) - one(T))
        f_R = p_star_guess > p_R ? (p_star_guess - p_R) * sqrt((T(2.0) / ((gamma + one(T)) * rho_R)) / (p_star_guess + p_R * (gamma - one(T)) / (gamma + one(T)))) : (T(2.0) * c_R / (gamma - one(T))) * ((p_star_guess / p_R)^((gamma - one(T)) / (T(2.0) * gamma)) - one(T))
        return f_L + f_R + (u_R - u_L)
    end

    # Newton iteration for p*. Tolerance and floor are relative to the data (absolute 1e-9 values made the solution
    # scale dependent: wrong star states for pressures ~1e-8, and in Float32 the tolerance was never reached).
    u_scale = abs(u_L) + abs(u_R) + c_L + c_R
    p_floor = eps(T) * min(p_L, p_R)
    p_star  = T(0.5) * (p_L + p_R)
    for _ in 1:(vacuum ? 0 : 100)
        f_p = pressure_func(p_star)
        if abs(f_p) <= 16 * eps(T) * u_scale; break; end
        dfdp = (pressure_func(p_star * T(1.001)) - f_p) / (p_star * T(0.001))
        dfdp > zero(T) || break                        # f is increasing in p*; a non-positive slope is round-off
        p_star = max(p_floor, p_star - f_p / dfdp)
    end

    f_L_final = p_star > p_L ? (p_star - p_L) * sqrt((T(2.0) / ((gamma + one(T)) * rho_L)) / (p_star + p_L * (gamma - one(T)) / (gamma + one(T)))) : (T(2.0) * c_L / (gamma - one(T))) * ((p_star / p_L)^((gamma - one(T)) / (T(2.0) * gamma)) - one(T))
    u_star = u_L - f_L_final

    return function exact_euler_riemann(st::SVector)
        t = T(st[end])
        x = T(st[1])
        
        if t <= zero(T); return ic(SVector{1, T}(x)); end
        
        s_query = σ * (x - x0) / t
        rho_final, u_final, p_final = zero(T), zero(T), zero(T)

        if vacuum
            if s_query <= u_L - c_L                                  # left state
                rho_final, u_final, p_final = rho_L, u_L, p_L
            elseif s_query < S_vac_L                                 # left rarefaction fan
                u_final = (T(2.0) / (gamma + one(T))) * (c_L + (gamma - one(T)) / T(2.0) * u_L + s_query)
                c_final = c_L - (gamma - one(T)) / T(2.0) * (u_final - u_L)
                rho_final = rho_L * (c_final / c_L)^(T(2.0) / (gamma - one(T)))
                p_final = p_L * (rho_final / rho_L)^gamma
            elseif s_query <= S_vac_R                                # vacuum: ρ = p = 0 (and zero momentum)
                rho_final, u_final, p_final = zero(T), zero(T), zero(T)
            elseif s_query < u_R + c_R                               # right rarefaction fan
                u_final = (T(2.0) / (gamma + one(T))) * (-c_R + (gamma - one(T)) / T(2.0) * u_R + s_query)
                c_final = c_R + (gamma - one(T)) / T(2.0) * (u_final - u_R)
                rho_final = rho_R * (c_final / c_R)^(T(2.0) / (gamma - one(T)))
                p_final = p_R * (rho_final / rho_R)^gamma
            else                                                     # right state
                rho_final, u_final, p_final = rho_R, u_R, p_R
            end
        elseif s_query <= u_star # Left of contact
            if p_star > p_L # Left Shock
                S_L = u_L - c_L * sqrt((gamma + one(T)) / (T(2.0) * gamma) * (p_star / p_L) + (gamma - one(T)) / (T(2.0) * gamma))
                rho_star_L = rho_L * ((p_star / p_L) + (gamma - one(T)) / (gamma + one(T))) / (one(T) + (p_star / p_L) * (gamma - one(T)) / (gamma + one(T)))
                rho_final, u_final, p_final = s_query <= S_L ? (rho_L, u_L, p_L) : (rho_star_L, u_star, p_star)
            else # Left Rarefaction
                S_head_L = u_L - c_L
                S_tail_L = u_star - c_L * (p_star / p_L)^((gamma - one(T)) / (T(2.0) * gamma))
                if s_query <= S_head_L; rho_final, u_final, p_final = rho_L, u_L, p_L
                elseif s_query >= S_tail_L; rho_final, u_final, p_final = rho_L * (p_star / p_L)^(one(T) / gamma), u_star, p_star
                else
                    u_final = (T(2.0) / (gamma + one(T))) * (c_L + (gamma - one(T)) / T(2.0) * u_L + s_query)
                    c_final = c_L - (gamma - one(T)) / T(2.0) * (u_final - u_L)
                    rho_final = rho_L * (c_final / c_L)^(T(2.0) / (gamma - one(T)))
                    p_final = p_L * (rho_final / rho_L)^gamma
                end
            end
        else # Right of contact
            if p_star > p_R # Right Shock
                S_R = u_R + c_R * sqrt((gamma + one(T)) / (T(2.0) * gamma) * (p_star / p_R) + (gamma - one(T)) / (T(2.0) * gamma))
                rho_star_R = rho_R * ((p_star / p_R) + (gamma - one(T)) / (gamma + one(T))) / (one(T) + (p_star / p_R) * (gamma - one(T)) / (gamma + one(T)))
                rho_final, u_final, p_final = s_query >= S_R ? (rho_R, u_R, p_R) : (rho_star_R, u_star, p_star)
            else # Right Rarefaction
                S_head_R = u_R + c_R
                S_tail_R = u_star + c_R * (p_star / p_R)^((gamma - one(T)) / (T(2.0) * gamma))
                if s_query >= S_head_R; rho_final, u_final, p_final = rho_R, u_R, p_R
                elseif s_query <= S_tail_R; rho_final, u_final, p_final = rho_R * (p_star / p_R)^(one(T) / gamma), u_star, p_star
                else
                    u_final = (T(2.0) / (gamma + one(T))) * (-c_R + (gamma - one(T)) / T(2.0) * u_R + s_query)
                    c_final = c_R + (gamma - one(T)) / T(2.0) * (u_final - u_R)
                    rho_final = rho_R * (c_final / c_R)^(T(2.0) / (gamma - one(T)))
                    p_final = p_R * (rho_final / rho_R)^gamma
                end
            end
        end

        return SVector{3, T}(rho_final, σ * rho_final * u_final, p_final / (gamma - one(T)) + T(0.5) * rho_final * u_final^2)
    end
end