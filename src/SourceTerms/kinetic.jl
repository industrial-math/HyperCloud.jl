export Kin2Macro, RelaxationSourceTerm

"""
    Kin2Macro{NM, NK}

A mapping structure bridging kinetic (`NK`) and macroscopic (`NM`) state components.
"""
struct Kin2Macro{NM, NK}
    ranges::NTuple{NM, UnitRange{Int}}
    k_to_m::NTuple{NK, Int}
end

function Kin2Macro(edges::Union{Vector{Int},Tuple})
    NM = length(edges) - 1
    NK = edges[end] - 1
    ranges = ntuple(i -> edges[i]:(edges[i+1]-1), NM)
    
    k_to_m_array = zeros(Int, NK)
    for m in 1:NM
        for k in ranges[m]
            k_to_m_array[k] = m
        end
    end
    
    return Kin2Macro{NM,NK}(ranges, Tuple(k_to_m_array))
end

@inline (km::Kin2Macro{NM,NK})(v::AbstractVector) where {NM,NK} = State{NM}(ntuple(i -> sum(v[k] for k in km.ranges[i]), Val(NM)))
@inline (km::Kin2Macro{NM,NK})(k::Int) where {NM,NK} = km.k_to_m[k]

@inline function flux_dot(F::Flux{D, NM, T}, m_idx::Int, scaled_inv_speed::Space{D, T}) where {D, NM, T}
    return sum(ntuple(d -> F[d][m_idx] * scaled_inv_speed[d], Val(D)))
end

# =========================================================================
# LOCAL RELAXATION SOURCE TERM
# =========================================================================
"""
    RelaxationSourceTerm{D, NM, NK, T, MEQ} <: AbstractImplicitSourceTerm

Models the stiff local relaxation of a kinetic system toward the macroscopic Maxwellian equilibrium state.

# Constructors
- `RelaxationSourceTerm(km, eps, coeffs, macro_eq, eq_kin, interior_factor)`: Precomputes the scaled inverse kinetic wave speeds utilizing the `kinetic_wave_speed` API, scaling them by the `interior_factor` (which defaults to the spatial dimension `D`). It stores the inverse of the relaxation parameter (`eps`) to optimize the runtime implicit solve.
"""
struct RelaxationSourceTerm{D, NM, NK, T, MEQ <: HyperbolicPDE} <: AbstractImplicitSourceTerm
    km::Kin2Macro{NM, NK}
    macro_eq::MEQ
    inv_epsilon::T
    coefficients::State{NM, T}
    scaled_inv_speeds::SVector{NK, Space{D, T}}
    epsilon::T
end

# Keep the raw-field constructors, which take the inverse rather than epsilon.
function RelaxationSourceTerm{D, NM, NK, T, MEQ}(km, macro_eq, inv_epsilon, coefficients,
                                                scaled_inv_speeds) where {D, NM, NK, T, MEQ}
    return RelaxationSourceTerm{D, NM, NK, T, MEQ}(
        km, macro_eq, inv_epsilon, coefficients, scaled_inv_speeds, inv(T(inv_epsilon)))
end

function RelaxationSourceTerm(km::Kin2Macro{NM, NK}, macro_eq::MEQ, inv_epsilon::T,
                              coefficients::State{NM, T}, scaled_inv_speeds::SVector{NK, Space{D, T}}) where {D, NM, NK, T, MEQ}
    return RelaxationSourceTerm{D, NM, NK, T, MEQ}(km, macro_eq, inv_epsilon, coefficients, scaled_inv_speeds)
end

function RelaxationSourceTerm(
    km::Kin2Macro{NM, NK}, 
    eps::T, 
    coeffs::State{NM, T}, 
    macro_eq::HyperbolicPDE{D, NM, T},
    eq_kin::HyperbolicPDE{D, NK, T}, 
    interior_factor::T = T(D)
) where {D, NM, NK, T}
    
    # We now extract speeds using the generic kinetic_wave_speed API instead of hardcoded .vel
    scaled_inv_speeds = ntuple(Val(NK)) do k
        Space{D, T}(ntuple(Val(D)) do d
            v = kinetic_wave_speed(eq_kin, d, k)
            abs(v) > T(1e-14) ? interior_factor / v : zero(T)
        end)
    end
    
    return RelaxationSourceTerm(
        km, macro_eq, one(T) / eps, coeffs, SVector{NK, Space{D, T}}(scaled_inv_speeds), eps
    )
end

# Component `k` of the kinetic Maxwellian of the macroscopic state `u_macro` with the flux `flux_vals`
@inline function _kinetic_maxwellian(rs::RelaxationSourceTerm, u_macro, flux_vals, k::Int)
    m_idx = rs.km(k)
    return rs.coefficients[m_idx] * (u_macro[m_idx] + flux_dot(flux_vals, m_idx, rs.scaled_inv_speeds[k]))
end

@inline function evaluate_source(rs::RelaxationSourceTerm{D, NM, NK, T}, U_kinetic::State{NK, T}, p_idx::Int, pg::ParticleGrid, t::Real) where {D, NM, NK, T}
    u_macro = rs.km(U_kinetic)
    flux_vals = flux(rs.macro_eq, u_macro)
    return State{NK, T}(ntuple(Val(NK)) do k
        @inline
        delta = _kinetic_maxwellian(rs, u_macro, flux_vals, k) - U_kinetic[k]
        # At subnormal epsilon even a representable rate can have an overflowing reciprocal.
        isfinite(rs.inv_epsilon) ? delta * rs.inv_epsilon : delta / rs.epsilon
    end)
end


@inline function implicit_solve(
    rs::RelaxationSourceTerm{D, NM, NK, T}, 
    Y_in::State{NK, T},                
    dt_coeff::Real,              
    p_idx::Int,
    pg::ParticleGrid,
    t::Real      
) where {D, NM, NK, T}
    
    dt = T(dt_coeff)
    dt_over_eps = isfinite(rs.inv_epsilon) ? dt * rs.inv_epsilon : dt / rs.epsilon
    u_macro = rs.km(Y_in)
    flux_vals = flux(rs.macro_eq, u_macro)

    if isinf(dt_over_eps)
        # Divide the numerator and denominator by dt/epsilon before it can form Inf/Inf.
        eps_over_dt = rs.epsilon / dt
        scaled_denom = inv(one(T) + eps_over_dt)
        return State{NK, T}(ntuple(Val(NK)) do k
            @inline
            (Y_in[k] * eps_over_dt + _kinetic_maxwellian(rs, u_macro, flux_vals, k)) * scaled_denom
        end)
    end
    denom = one(T) / (one(T) + dt_over_eps)
    return State{NK, T}(ntuple(Val(NK)) do k
        @inline
        (Y_in[k] + dt_over_eps * _kinetic_maxwellian(rs, u_macro, flux_vals, k)) * denom
    end)
end

# =========================================================================
# 1. SET INITIAL CONDITIONS
# =========================================================================

# --- LOCAL Relaxation Initialization ---
function set_initial_conditions!(
    pg::ParticleGrid{D, NK}, 
    st::RelaxationSourceTerm{D, NM, NK},     
    IC::InitialCondition,
    eq_macro::HyperbolicPDE{D}
) where {D, NM, NK}
    
    set_states!(pg) do pos
        u_val = IC(pos)                      # Macro State{NM}
        flux_vals = flux(eq_macro, u_val)    # Flux{D, NM}
        State{NK}(ntuple(k -> _kinetic_maxwellian(st, u_val, flux_vals, k), Val(NK)))   # the kinetic Maxwellian
    end
    return nothing
end
