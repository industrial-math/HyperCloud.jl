export extract_namespace

"""
    extract_namespace(params::Dict, prefix::Symbol; separator::String="_")

Extracts all keys from a dictionary that start with the given `prefix` followed by the `separator` (e.g., `PDE_name`). Leaves the values exactly as they are (preserving tuples for hashing) and returns a new dictionary with the stripped keys.
"""
function extract_namespace(params::Dict, prefix::Symbol; separator::String="_")
    prefix_str = string(prefix) * separator
    first_suffix = ncodeunits(prefix_str) + 1
    
    extracted = Dict{Symbol, Any}()
    for (k, v) in params
        k_str = string(k)
        if startswith(k_str, prefix_str)
            new_key = Symbol(k_str[first_suffix:end])
            extracted[new_key] = v
        end
    end
    return extracted
end

@inline get_D(::HyperbolicPDE{D}) where {D} = D
@inline get_M(::HyperbolicPDE{D,M}) where {D,M} = M

include("run.jl")
include("direct.jl")
include("kinetic.jl")
include("bgk.jl")
include("open_flow.jl")
include("cfl_limits.jl")
include("wall_conservation.jl")
