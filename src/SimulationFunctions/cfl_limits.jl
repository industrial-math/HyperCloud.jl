# =========================================================================
# THE CFL NUMBER OF KINETIC RUNS: A CHECK AGAINST THE MEASURED STABILITY LIMITS
#
# `Time_CFL` scales HyperCloudCore's CFL step, which for the discrete-velocity models is set by the largest node speed
# of the velocity grid on every axis at once and carries a factor 1/D (docs: "Time step of kinetic runs"). The runs are
# stable far beyond CFL 1; the limits below are the largest CFL numbers measured stable (2026-12-11, ARS222 + MUSCL2 with
# the Venkatakrishnan limiter, periodic waves and lid-driven cavities with ordinary and conservative walls, free bodies,
# a rotating piece, the He–Ar orifice, Float32 and Float64, jittered and lattice clouds): the smallest over the cases of
# a dimension, rounded down (`free`: 1.48 / 3.22 / 5.66 measured without collisions). They hold for any relaxation
# time. A stiff collision (Δt ≥ 10 τ, constant τ) damps the fast velocity nodes, and the stiffly accurate tableaus then
# run stably at larger numbers (`stiff`: 3.7 / 8.0 / 8.4 measured, the 2-D value at Δt/τ ≈ 15, lowered for Δt/τ just
# above 10). Not checked: a free body much lighter than the gas (density 0.01 of the gas: 2.7 in 2-D).
# A run above its limit gets one warning; nothing is changed or refused.
# =========================================================================

# The limits per dimension (1-D, 2-D, 3-D): `free` for any τ, `stiff` with Δt ≥ 10 τ and a stiffly accurate tableau
const _KINETIC_CFL_LIMITS = (free = (1.4, 3.2, 5.5), stiff = (3.5, 7.0, 7.0))
# The tableaus whose implicit part damps a stiff collision at large Δt/τ: a stiffly accurate implicit part (`b̃` the last
# row of `Ã`, which is implicit), as ARS222, IMEX Euler and SSP2(3,3,2) (measured). ARS233 is not, and its limit at
# τ = 1e-3 was the one of any τ; explicit tableaus treat the collision explicitly.
_stiffly_accurate(tab) = false
_stiffly_accurate(tab::HyperCloudCore.IMEXButcherTableau) =
    tab.a[end, end] > 0 && isapprox(collect(tab.b), collect(tab.a[end, :]); atol = 1e-12)

_check_cfl(run, context::Dict, pg, cfl::Real) = nothing
_check_cfl(run::Union{_BGKRun, _BlockRun, _DeviceRun}, context::Dict, pg, cfl::Real) =
    _check_kinetic_cfl(run.eq, context[:Tableau], cfl, () -> _cfl_step(run, context, pg))

# The step at CFL 1 of the run's set-up (only needed for a constant relaxation time; the wave speeds of the BGK models
# do not depend on the state). `NaN` if it cannot be evaluated: the check then uses the limit for any τ.
function _cfl_step(run, context::Dict, pg)
    try
        return Float64(get_time_step(pg, run.eq, context[:Scheme]))
    catch
        return NaN
    end
end

"""
    _kinetic_cfl_limit(eq, tableau, cfl, dt1) -> (limit, stiff::Bool)

The largest CFL number measured stable for kinetic runs of the dimension of `eq` (see `_KINETIC_CFL_LIMITS`), and
whether the stiff limit applies: a constant relaxation time `τ` with `cfl · dt1() ≥ 10 τ` and a stiffly accurate
tableau. `dt1` is a function returning the CFL step at CFL 1 (called only when needed).
"""
function _kinetic_cfl_limit(eq, tableau, cfl::Real, dt1)
    D = get_D(eq)
    free, stiffl = _KINETIC_CFL_LIMITS.free[D], _KINETIC_CFL_LIMITS.stiff[D]
    cfl > free || return (free, false)                # (no step needed below the limit for any τ)
    τ = _constant_tau(eq)
    (τ === nothing || !_stiffly_accurate(tableau)) && return (free, false)
    step = dt1()
    return isfinite(step) && cfl * step >= 10 * τ ? (stiffl, true) : (free, false)
end

_constant_tau(eq) = nothing
_constant_tau(eq::BGKEquation) = _constant_tau(eq.relaxation)
_constant_tau(m::ConstantRelaxationTime) = isfinite(m.tau) && m.tau > 0 ? Float64(m.tau) : nothing
_constant_tau(::RelaxationTimeModel) = nothing

function _check_kinetic_cfl(eq, tableau, cfl::Real, dt1)
    limit, stiff = _kinetic_cfl_limit(eq, tableau, cfl, dt1)
    cfl > limit || return false
    @warn "Time_CFL = $cfl is above the largest CFL number measured stable for $(get_D(eq))-D kinetic runs " *
          (stiff ? "with a stiff collision (Δt ≥ 10 τ), $limit" : "at any relaxation time, $limit") *
          ": the run may blow up. See the documentation page \"Time step of kinetic runs\" for the limits and the time error."
    return true
end
