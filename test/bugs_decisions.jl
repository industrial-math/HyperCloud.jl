@testset "BGK velocity nodes must be strictly increasing" begin
    weights = SVector(1.0, 1.0, 1.0, 1.0)
    rel = ConstantRelaxationTime(1.0)
    for nodes in (SVector(-1.0, 4.0, 0.0, 1.0), SVector(-1.0, 0.0, 0.0, 1.0))
        @test_throws ArgumentError("BGKEquation: nodes must be strictly increasing") BGKEquation(Val(1), nodes, weights, 3.0, rel)
    end
    for kind in (:uniform, :gauss_hermite)
        nodes, weights = velocity_grid(kind, 4, 6.0)
        eq = BGKEquation(Val(1), nodes, weights, 3.0, rel)
        @test max_eigenvalue(eq, ones(SVector{4, Float64}), 1, 0.2) == maximum(abs, nodes .- 0.2)
    end
end
