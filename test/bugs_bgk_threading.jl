@inline function _batch_equilibrium_components!(i, out, first_index, eq, alphas)
    k = first_index + i - 1
    @inbounds out[k] = equilibrium_component(eq, alphas[k], mod1(k, num_velocities(eq)))
    return nothing
end

@testset "BGK Maxwellian exponent has a fixed reduction order" begin
    eq = BGKEquation(Val(2), velocity_grid(:uniform, 8, 3.0)..., 5 / 3, ConstantRelaxationTime(1.0))
    kernel_eq = kernel_tables(Array, eq)
    nv = num_velocities(eq)
    n = 4 * nv
    alphas = [SVector(-2.0, 0.05, -0.25, -1.1 + 0.01 * div(k - 1, nv)) for k in 1:n]

    function components(chunk_size)
        out = Vector{Float64}(undef, n)
        for start in 1:chunk_size:n
            len = min(chunk_size, n - start + 1)
            foreach_particle(_batch_equilibrium_components!, get_backend(), len, (out, start, kernel_eq, alphas))
        end
        return reinterpret(UInt64, out)
    end

    # Compare layouts and a scalar reference. Some compiler configurations
    # reassociated the SIMD dot the same way for both layouts.
    batched = components(n)
    @test batched == components(37)
    if get_backend() isa PolyesterBackend
        expected = map(1:n) do k
            v, _ = velocity_node(eq, mod1(k, nv))
            a, b, c, d = alphas[k]
            θ = -1 / d
            lognorm = (0.5 * eq.K) * log(2π * θ)
            exp((a + b * v[1] + c * v[2]) + d * (0.5 * sum(abs2, v)) + lognorm)
        end
        @test batched == reinterpret(UInt64, expected)
    end
end
