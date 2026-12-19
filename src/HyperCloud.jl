module HyperCloud

using Reexport

@reexport using PDEStudioCore
@reexport using HyperCloudCore

import HyperCloudCore: flux, max_eigenvalue, is_admissible, cons2prim, wave_speed, fluid_velocity, implicit_solve, evaluate_source
# (the kernel forms of the kinetic equations: `adapt_structure` methods for HyperCloudCore's `kernel_tables`)
using Adapt

using StaticArrays
using LinearAlgebra
using ProgressMeter
# User configuration files also run in HyperCloud and may use these bindings.
using Random
using Dates
import JLD2
import PrecompileTools
import SHA

const _PROGRESS_BAR = Ref(true)
const _PROGRESS_INTERVAL = Ref(1.0)

"""
    enable_progress_bar!(enabled::Bool)

Use a progress bar (`true`, the default) or periodic log messages (`false`) in subsequent simulation runs.
"""
enable_progress_bar!(b::Bool) = (_PROGRESS_BAR[] = b)

"""
    set_progress_interval!(seconds::Real)

Set the wall-clock interval for progress updates in subsequent simulation runs. The default is one second.
"""
set_progress_interval!(t::Real) = (_PROGRESS_INTERVAL[] = Float64(t))

include("device.jl")
include("checkpoint.jl")
include("ICs/_main.jl")
include("PDEs/_main.jl")
include("BoundaryConditions/_main.jl")
include("param_identity.jl")
include("SurfaceFiles/_main.jl")
include("SourceTerms/_main.jl")
include("Examples/_main.jl")
include("Builder/_main.jl")
include("SimulationFunctions/_main.jl")

include("inbuilt_methods.jl")
include("time_integration.jl")
include("macros.jl")
include("precompile.jl")   # (last: the workload runs the finished module)

export @sim, @plot, @backup
export enable_progress_bar!, set_progress_interval!

function __init__()
    set_target_module!(@__MODULE__)
end
end
