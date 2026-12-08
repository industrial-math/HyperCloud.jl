export LinearAdvection

"""
    LinearAdvection{D, M, T, L} <: HyperbolicPDE{D, M, T}

Implements N-dimensional, M-variable coupled linear advection systems. 

# Fields
- `vel::Velocity{D, M, T, L}`: The constant advective velocity matrices for each spatial dimension.
- `max_eigs::SVector{D, T}`: The precomputed spectral radius (maximum absolute eigenvalue) for each spatial matrix, used to optimize runtime execution.

# Constructors
- `LinearAdvection(velocities, ::Type{T}=eltype(velocities[1]))`: Automatically extracts the spatial dimension `D` and system size `M` from the provided velocity matrices and precomputes the exact spectral radii.
"""
struct LinearAdvection{D, M, T, L} <: HyperbolicPDE{D, M, T}
    vel::Velocity{D, M, T, L}
    max_eigs::SVector{D, T}
end

# Smart constructor
function LinearAdvection(velocities, ::Type{T}=eltype(velocities[1])) where {T}
    vel_svec = param2vel(velocities, T)
    
    D = length(vel_svec)
    M = size(vel_svec[1], 1)
    L = M * M # Extract the total length parameter
    
    # Precompute the exact spectral radius
    max_eigs = SVector{D, T}(ntuple(d -> T(maximum(abs.(eigvals(Matrix(vel_svec[d]))))), Val(D)))
    
    return LinearAdvection{D, M, T, L}(vel_svec, max_eigs)
end

@inline function flux(eq::LinearAdvection{D, M, T}, U::State) where {D, M, T}
    return Flux{D, M, T}(ntuple(Val(D)) do d
        State{M, T}(eq.vel[d] * U)
    end)
end

# The wave speed bound in a frame moving at `shift` (HyperCloudCore's hook; `shift = 0` on a grid at rest): the exact
# relative speed |c_d − shift| of scalar advection; for a system the precomputed spectral radius plus |shift| (safe: the
# bound of a coupled system's eigenvalues is not tabulated)
@inline max_eigenvalue(eq::LinearAdvection{D, M, T}, U::State, d::Int, shift::Real) where {D, M, T} =
    M == 1 ? abs(eq.vel[d][1, 1] - T(shift)) : eq.max_eigs[d] + abs(T(shift))

# The signed speed of scalar advection (the upwind schemes, WENO, UpwindFlux; systems need none). HyperCloudCore derives
# the transport velocity of the Lagrangian movers from it (`fluid_velocity`: the speeds along all axes).
@inline wave_speed(eq::LinearAdvection{D, 1}, U::State, d::Int) where {D} = eq.vel[d][1, 1]

# Fulfill the core API for kinetic relaxation speeds
@inline function kinetic_wave_speed(eq::LinearAdvection{D, NK, T}, d::Int, k::Int) where {D, NK, T}
    return eq.vel[d][k,k]
end

# ---------------------------------------------------------
# Analytic Closures
# ---------------------------------------------------------

function analytic_closure(eq::LinearAdvection{D, M, T}, ic::InitialCondition, geom::GeometricDomain) where {D, M, T}
    # 1. Safety Check: Ensure multi-dimensional system matrices commute. The tolerance is relative to the
    # matrix norms (round-off of the products scales with them) and to the precision T.
    tol = sqrt(eps(T))
    if D > 1
        for i in 1:D
            for j in (i+1):D
                Ai, Aj = eq.vel[i], eq.vel[j]
                if norm(Ai * Aj - Aj * Ai) > tol * norm(Ai) * norm(Aj)
                    error("Velocity matrices for dimensions $i and $j do not commute. Analytic ray-tracing closure is not mathematically valid for this system.")
                end
            end
        end
    end

    mins = geom.mins
    maxs = geom.maxs
    is_per = geom.is_periodic
    
    # 2. System Eigendecomposition (Safe to sum since they commute)
    vel_sum = sum(eq.vel)
    F = eigen(Matrix(vel_sum)) 
    
    # Force the eigen decomposition back into the requested precision T
    R = SMatrix{M, M, T}(real.(F.vectors))
    L = inv(R)
    
    # The eigenvectors of Σ_d A_d only diagonalise every A_d if its eigenvalues are simple (or the
    # family is diagonal). Verify instead of silently tracing wrong wave speeds.
    for d in 1:D
        Λ = L * eq.vel[d] * R
        off = maximum(abs(Λ[i, j]) for i in 1:M, j in 1:M if i != j; init = zero(T))
        off <= tol * max(one(T), maximum(abs, Λ)) || error(
            "Velocity matrix of dimension $d is not diagonalised by the eigenvectors of the summed system " *
            "(repeated eigenvalues); the analytic ray-tracing closure cannot be built for this system.")
    end

    wave_speeds = SVector{M, SVector{D, T}}(ntuple(Val(M)) do m
        SVector{D, T}(ntuple(Val(D)) do d
            (L * eq.vel[d] * R)[m, m]
        end)
    end)
    
    return function exact_linear_system(st::SVector)
        # Ensure spacetime vector inputs are properly cast to T
        t = T(st[end])
        pos = SVector{D, T}(ntuple(d -> T(st[d]), Val(D))) 
        
        u_final = zeros(MVector{M, T})
        
        # 3. Characteristic Tracing
        for m in 1:M
            vel_m = wave_speeds[m]
            
            pos0 = pos - vel_m * t
            
            pos0 = SVector{D, T}(ntuple(Val(D)) do d
                if is_per[d]
                    mins[d] + mod(pos0[d] - mins[d], maxs[d] - mins[d])
                else
                    pos0[d]
                end
            end)
            
            u0 = ic(pos0)
            
            # Project into characteristic variables
            w_m = zero(T)
            for k in 1:M
                w_m += L[m, k] * u0[k]
            end
            
            # Reconstruct into physical variables
            for k in 1:M
                u_final[k] += R[k, m] * w_m
            end
        end
        
        return State{M, T}(Tuple(u_final))
    end
end