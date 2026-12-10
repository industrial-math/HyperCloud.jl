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

@testset "BGK mixture collision constants match the number of species" begin
    ctx = Dict{Symbol, Any}(:T => Float64)
    conf = Dict{Symbol, Any}(:name => :bgk_mixture, :D => 1, :masses => (1.0, 2.0),
                            :epsilon => Inf, :Nv => 8, :vmax => 6.0)
    for rows in (((1.0, 2.0, 99.0), (2.0, 1.0, 99.0)), ((1.0, 2.0), (2.0, 1.0), (3.0, 4.0)),
                 ((1.0,), (2.0, 1.0)), ((1.0, 2.0),))
        @test_throws ArgumentError("BGK mixture: :lambda must have 2 rows of length 2 for 2 species") build_equation(merge(conf, Dict(:lambda => rows)), ctx)
    end
    eq = build_equation(merge(conf, Dict(:lambda => ((1.0, 2.0), (2.0, 1.0)))), ctx)
    @test eq.lambda == [1.0 2.0; 2.0 1.0]
end
