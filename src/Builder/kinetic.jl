export build_kinetic_system

"""
    build_kinetic_system(kin_conf::Dict, context::Dict)

Constructs the kinetic equation and relaxation source term for kinetic simulations.
Requires a `:velocities` key in the kinetic configuration dictionary. The velocities must let the
kinetic Maxwellian reproduce the conserved state and macroscopic flux for each component. Extracts the relaxation parameter (`epsilon`; `0` is the stiff limit, `Inf` no relaxation, a negative value, NaN or a positive value that underflows to zero in `T` raise an `ArgumentError`), edge indices (`indices`), and `interior_factor` to build a `Kin2Macro` mapping, a `LinearAdvection` kinetic equation, and a `RelaxationSourceTerm`. Returns the tuple `(eq_kin, source_term)`.
"""
function build_kinetic_system(kin_conf::Dict, context::Dict)
    T = context[:T]::DataType
    D = context[:D]::Int
    NM = context[:M]::Int
    eq_macro = context[:Equation]
    
    if !haskey(kin_conf, :velocities)
        error("Kinetic simulation requested, but no ':velocities' found in the Kinetic configuration namespace.")
    end
    
    relax_config = kin_conf[:velocities]::Tuple
    relax_eps = _relaxation_time(kin_conf[:epsilon], T)
    relax_indices = collect(Int, kin_conf[:indices])      # a Vector or a tuple, as for every other key
    eq_kin = LinearAdvection(relax_config, T)
    NK = get_M(eq_kin)
    # (one range of kinetic components per macroscopic component: a list of another length was a bare BoundsError)
    (length(relax_indices) == NM + 1 && issorted(relax_indices; lt = <=) && first(relax_indices) == 1 &&
     last(relax_indices) == NK + 1) ||
        throw(ArgumentError(":Kinetic_indices must be the $(NM + 1) increasing edges of the ranges of kinetic components of the $NM " *
                            "component(s) of $(nameof(typeof(eq_macro))), from 1 to the number of kinetic components + 1 = " *
                            "$(NK + 1); got $(relax_indices)"))

    km = Kin2Macro(relax_indices)
    
    coeffs = State{NM, T}(ntuple(m -> one(T) / T(relax_indices[m+1] - relax_indices[m]), Val(NM)))
    interior_factor = T(get(kin_conf, :interior_factor, D)) 
    
    source_term = RelaxationSourceTerm(km, relax_eps, coeffs, eq_macro, eq_kin, interior_factor)
        
    _check_kinetic_velocities(source_term, eq_kin, eq_macro)
    return eq_kin, source_term
end

# `:Kinetic_epsilon` in the precision of the run, checked after the conversion (so an underflow in `Float32` follows the
# same rule as the value itself): `0` is the stiff limit and `Inf` the collisionless one (no relaxation), both valid; a
# negative value (anti-relaxation) and NaN are refused, and so is a positive value that becomes `0` in `T`, which would
# otherwise silently be the stiff limit.
function _relaxation_time(value::Real, ::Type{T}) where {T}
    eps = T(value)
    (isnan(eps) || eps < 0 || (iszero(eps) && value < 0)) &&
        throw(ArgumentError(":Kinetic_epsilon must be a relaxation time >= 0 (0: the stiff limit, Inf: no relaxation); got $value"))
    (iszero(eps) && value > 0) &&
        throw(ArgumentError(":Kinetic_epsilon = $value is positive but underflows to zero in $T, which would be the stiff " *
                            "limit; pass 0 for the stiff limit or a value representable in $T"))
    return iszero(eps) ? zero(T) : eps      # (-0.0 would give a reciprocal of -Inf)
end

# Check the coefficients of the moment identities on the host. The equilibrium is linear in
# the conserved component and its fluxes, so the state and flux basis vectors suffice.
function _check_kinetic_velocities(st::RelaxationSourceTerm{D, NM, NK, T}, eq_kin, eq_macro) where {D, NM, NK, T}
    for m in 1:NM
        _check_kinetic_moments(st, eq_kin, m, one(T), zero(Space{D, T}))
        for d in 1:D
            F = Space{D, T}(ntuple(j -> T(j == d), Val(D)))
            _check_kinetic_moments(st, eq_kin, m, zero(T), F)
        end
    end
    return nothing
end

# Burgers has the same quadratic flux along every axis, independent of the linear state term.
function _check_kinetic_velocities(st::RelaxationSourceTerm{D, 1, NK, T}, eq_kin, ::BurgersEquation) where {D, NK, T}
    _check_kinetic_moments(st, eq_kin, 1, one(T), zero(Space{D, T}))
    _check_kinetic_moments(st, eq_kin, 1, zero(T), ones(Space{D, T}))
    return nothing
end

# For linear advection the fluxes are linear in the state, including for coupled systems.
function _check_kinetic_velocities(st::RelaxationSourceTerm{D, NM, NK, T}, eq_kin, eq_macro::LinearAdvection) where {D, NM, NK, T}
    for j in 1:NM
        u = State{NM, T}(ntuple(i -> T(i == j), Val(NM)))
        F = flux(eq_macro, u)
        for m in 1:NM
            _check_kinetic_moments(st, eq_kin, m, u[m], Space{D, T}(ntuple(d -> F[d][m], Val(D))))
        end
    end
    return nothing
end

function _check_kinetic_moments(st::RelaxationSourceTerm{D, NM, NK, T}, eq_kin, m, u, F) where {D, NM, NK, T}
    ks = st.km.ranges[m]
    f = [st.coefficients[m] * (u + sum(F .* st.scaled_inv_speeds[k])) for k in ks]
    _kinetic_moment_matches(f, u) || throw(ArgumentError(
        ":Kinetic_velocities must reproduce the conserved moment of component $m (check :Kinetic_interior_factor as well)"))
    for d in 1:D
        vf = [kinetic_wave_speed(eq_kin, d, k) * fk for (k, fk) in zip(ks, f)]
        _kinetic_moment_matches(vf, F[d]) || throw(ArgumentError(
            ":Kinetic_velocities must reproduce the flux of component $m in direction $d (check :Kinetic_interior_factor as well)"))
    end
    return nothing
end

function _kinetic_moment_matches(values, target::T) where {T}
    magnitude = sum(abs, values)
    return isfinite(magnitude) && abs(sum(values) - target) <= 64eps(T) * max(magnitude, abs(target))
end
