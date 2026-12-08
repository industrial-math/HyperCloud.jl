export create_method, generate_relax_params, get_master_method_dict

# The keys the explicit (direct) methods drop from shared parameters (PDEStudioCore's `:ignore`): without the `Kinetic`
# namespace `run_simulation` runs the equation itself, so one shared configuration serves the direct and the kinetic methods
const ignore_relax = [:Kinetic_velocities, :Kinetic_epsilon, :Kinetic_indices, :Kinetic_interior_factor, :save_relax]

"""
    create_method(timestepper::Symbol, main_gradient::Symbol, order::Int; kwargs...)

Automatically generates a method ParamDict using the strict namespace API, names the solver (`:sim_func_name`) and
generates a standardized plot label:
`"<stepper><scheme><order>"` followed in parentheses by a non-default flux, the limiter (with its mode if not
`:hard`), and for MOOD the strategy, the criterion if it is not `:U2`, `on 1+4` for `MOOD_components = (1, 4)`,
`pre` / `CSD` for `MOOD_before_implicit` / `MOOD_shock_only`, and `δ=<MOOD_delta_relax>` if non-zero.

`sim_func_name` is stored as `:sim_func_name` (part of the parameter hash). Without it the name is guessed from the
stepper: `:run_kinetic_simulation` for the IMEX steppers (`:IMEXEuler`, `:ARS222`, `:ARS233`, `:PRSSP3`, `:SSP332`),
`:run_direct_simulation` otherwise. Both are aliases of [`run_simulation`](@ref), which takes the physics from the
parameters, so the guess only labels the method (an IMEX stepper on an equation without a `Kinetic` namespace is a direct
run); it stays because the name enters the hash of every parameter set built with `create_method`, the master method
dictionary's included. New configurations may pass `sim_func_name = :run_simulation`.
"""
function create_method(timestepper::Symbol, main_gradient::Symbol, order::Int;
                       main_flux::Symbol = :AlignedRusanov,
                       limiter::Symbol = :none,
                       limiter_mode::Symbol = :hard,
                       mood_criterion::Symbol = :none,
                       mood_strategy::Symbol = :EPD1,
                       sim_func_name::Union{Symbol, Nothing} = nothing,
                       custom_label::Union{String, Nothing} = nothing,
                       kwargs...)
                       
    # The stored solver name, guessed from the stepper when not given (only a label: `run_simulation` takes the physics
    # from the parameters; the guess stays, since the name enters the hash of every parameter set built here)
    if isnothing(sim_func_name)
        is_imex = timestepper ∈ (:ARS222, :ARS233, :IMEXEuler, :PRSSP3, :SSP332)
        sim_func_name = is_imex ? :run_kinetic_simulation : :run_direct_simulation
    end

    # Build the base ParamDict mapped directly to the new API Namespaces
    dict = Dict{Symbol, Any}(
        :Time_stepper => timestepper,
        :Scheme_name => main_gradient,
        :Scheme_order => order,
        :Flux_name => main_flux,
        :Limiter_name => limiter,
        :Limiter_mode => limiter_mode,
        :MOOD_criterion => mood_criterion,
        :MOOD_strategy => mood_strategy,
        :sim_func_name => sim_func_name
    )
    
    # Add any extra kwargs (like the ignore lists)
    for (k, v) in kwargs
        # (a string that is a name becomes a Symbol, as the keys of the builders are; any other string, an expression
        # for a shape or a note with spaces, stays a string)
        dict[Symbol(k)] = v isa String && Base.isidentifier(v) ? Symbol(v) : v
    end
    
    # Auto-Generate the Label
    if !isnothing(custom_label)
        name = custom_label
    else
        name = "$(timestepper)$(main_gradient)$(order)"
        
        mods = String[]
        if main_flux != :AlignedRusanov; push!(mods, string(main_flux)); end
        # the limiter mode and the MOOD relaxation only when not the default (`:hard`, 0), so the existing labels stay
        if limiter != :none; push!(mods, limiter_mode == :hard ? string(limiter) : "$(limiter) $(limiter_mode)"); end
        
        if mood_criterion != :none
            push!(mods, string(mood_strategy))
            if mood_criterion != :U2
                push!(mods, string(mood_criterion))
            end
            # the wrappers of the criterion (HyperCloudCore's `OnComponents`, `BeforeImplicit`, `ShockOnly`), only when asked for
            haskey(kwargs, :MOOD_components) && push!(mods, "on " * join(kwargs[:MOOD_components], "+"))
            get(kwargs, :MOOD_before_implicit, false) === true && push!(mods, "pre")
            get(kwargs, :MOOD_shock_only, false) === true && push!(mods, "CSD")
            δ = get(kwargs, :MOOD_delta_relax, 0)
            iszero(δ) || push!(mods, "δ=$(δ)")
        end
        
        if !isempty(mods)
            name *= "(" * join(mods, ",") * ")"
        end
    end
    
    return name => dict
end

"""
    get_master_method_dict()

Returns a MethodDict containing every standard numerical scheme in the Meshfree framework.
"""
function get_master_method_dict()
    methods = [
        "Analytical Solution" => Dict{Symbol, Any}(:sim_func_name => :run_direct_simulation),
        
        # =====================================================================
        # 1. STABLE BASELINES (1st Order)
        # =====================================================================
        create_method(:Euler, :Upwind, 1, ignore=ignore_relax, Scheme_upwind_alg_nd=:Classic),
        create_method(:RK2, :Upwind, 1, ignore=ignore_relax, Scheme_upwind_alg_nd=:Classic),
        create_method(:IMEXEuler, :Upwind, 1, Scheme_upwind_alg_nd=:Classic), 
        create_method(:SSP332, :Upwind, 1, Scheme_upwind_alg_nd=:Classic),
        create_method(:PRSSP3, :Upwind, 1, Scheme_upwind_alg_nd=:Classic),
        create_method(:RK2, :WENO, 2, ignore=ignore_relax),

        # =====================================================================
        # 2. EXPLICIT 2ND ORDER (RK2) - DIRECT
        # =====================================================================
        # (Upwind is strictly first order, so there is no RK2Upwind2.)
        create_method(:RK2, :MUSCL,  2, ignore=ignore_relax),
        create_method(:RK2, :MUSCL,  1, ignore=ignore_relax),
        create_method(:RK2, :MUSCL,  2, limiter=:VK, limiter_mode=:hard, ignore=ignore_relax),
        create_method(:RK2, :MUSCL,  2, limiter=:BJ, limiter_mode=:hard, ignore=ignore_relax),
        create_method(:RK2, :MUSCL,  2, limiter=:minmod, limiter_mode=:hard, ignore=ignore_relax),
        create_method(:RK2, :MUSCL,  2, mood_criterion=:U2, mood_strategy=:EPD0, MOOD_delta_relax = 0., ignore=ignore_relax),
        create_method(:RK2, :MUSCL,  2, mood_criterion=:U2, mood_strategy=:EPD1, MOOD_delta_relax = 0., ignore=ignore_relax),
        create_method(:RK2, :MUSCL,  2, mood_criterion=:U2, mood_strategy=:EPD2, MOOD_delta_relax = 0., ignore=ignore_relax),
        create_method(:RK2, :MUSCL,  2, mood_criterion=:U2, mood_strategy=:SEPD0, MOOD_delta_relax = 0., ignore=ignore_relax),
        create_method(:RK2, :MUSCL,  2, mood_criterion=:U1, mood_strategy=:EPD1, MOOD_delta_relax = 0., ignore=ignore_relax),
        create_method(:RK4SSP, :MUSCL,  4, mood_criterion=:only, ignore=ignore_relax),

        # =====================================================================
        # 3. RELAXATION 2ND ORDER (ARS222, SSP332) - KINETIC
        # =====================================================================
        create_method(:ARS222, :MUSCL,  2),
        create_method(:SSP332, :MUSCL,  2),
        create_method(:SSP332, :MUSCL,  2, limiter=:VK, limiter_mode=:hard),
        create_method(:SSP332, :MUSCL,  2, limiter=:minmod, limiter_mode=:hard),
        create_method(:SSP332, :MUSCL,  2, mood_criterion=:U2, mood_strategy=:EPD1, MOOD_delta_relax = 0.),
        create_method(:SSP332, :MUSCL,  2, mood_criterion=:U2, mood_strategy=:EPD2, MOOD_delta_relax = 0.),
        create_method(:SSP332, :MUSCL,  2, mood_criterion=:U2, mood_strategy=:SEPD0, MOOD_delta_relax = 0.),
        create_method(:SSP332, :MUSCL,  2, mood_criterion=:U1, mood_strategy=:EPD1, MOOD_delta_relax = 0.),

        # =====================================================================
        # 4. HIGH-ORDER (RK4 Direct / ARS233 Kinetic)
        # =====================================================================
        (create_method(:RK4SSP, :MUSCL, order, ignore=ignore_relax) for order in 2:5)...,
        (create_method(:RK4SSP, :MUSCL, order, limiter=:VK, limiter_mode=:hard, ignore=ignore_relax) for order in 2:5)...,
        (create_method(:RK4SSP, :MUSCL, order, mood_criterion=:U2, mood_strategy=:EPD1, MOOD_delta_relax = 0., ignore=ignore_relax) for order in 2:5)...,
        (create_method(:RK4SSP, :MUSCL, order, mood_criterion=:U2, mood_strategy=:EPD2, MOOD_delta_relax = 0., ignore=ignore_relax) for order in 2:5)...,
        (create_method(:PRSSP3, :MUSCL, order, mood_criterion=:U2, mood_strategy=:EPD1, MOOD_delta_relax = 0., ) for order in 2:5)...,
        (create_method(:RK4SSP, :MUSCL, order, limiter=:minmod, limiter_mode=:hard, ignore=ignore_relax) for order in 2:5)...
    ]
    
    return Dict(methods...)
end

"""
    generate_relax_params(v_mag::Real, dim::Integer, NM::Integer)

Generates symmetric kinetic velocities matching the native `Flux{D, NK}` tuple format 
along with the uniformly partitioned edge indices (`relax_indices`) for the kinetic system.
"""
generate_relax_params(v_mag::Real, dim::Integer, NM::Integer) = generate_relax_params(Float64(v_mag), Int(dim), Int(NM))
function generate_relax_params(v_mag::Float64, dim::Int, NM::Int)
    kin_per_macro = 2 * dim
    NK = kin_per_macro * NM
    
    relax_velocities = ntuple(Val(dim)) do d
        ntuple(Val(NK)) do k
            m_idx = div(k - 1, kin_per_macro)
            local_k = k - m_idx * kin_per_macro
            
            d_active = div(local_k - 1, 2) + 1
            is_positive = isodd(local_k)
            
            if d == d_active
                return is_positive ? v_mag : -v_mag
            else
                return 0.0
            end
        end
    end
    
    relax_indices = zeros(Int, NM + 1)
    relax_indices[1] = 1
    for m in 1:NM
        relax_indices[m+1] = relax_indices[m] + kin_per_macro
    end
    
    return relax_velocities, relax_indices
end