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

@testset "Kinetic velocity sets reproduce the conserved state and flux" begin
    for T in (Float32, Float64)
        macro_eq = BurgersEquation{1, T}()
        ctx = Dict{Symbol, Any}(:T => T, :D => 1, :M => 1, :Equation => macro_eq)
        conf = Dict{Symbol, Any}(:indices => (1, 3), :epsilon => 1e-4)
        @test_throws "flux of component 1 in direction 1" build_kinetic_system(merge(conf, Dict(:velocities => ((2.0, -3.0),))), ctx)
        @test_throws "conserved moment of component 1" build_kinetic_system(merge(conf, Dict(:velocities => ((1.0, 1.0, -2.0),), :indices => (1, 4))), ctx)
        conf[:velocities] = ((2.0, -2.0),)
        @test_throws "flux of component 1 in direction 1" build_kinetic_system(merge(conf, Dict(:interior_factor => 2)), ctx)
        eq, st = build_kinetic_system(conf, ctx)
        u = SVector(one(T))
        F = flux(macro_eq, u)
        f = SVector(ntuple(k -> HC._kinetic_maxwellian(st, u, F, k), 2))
        @test st.km(f) == u
        @test st.km(only(flux(eq, f))) == only(F)
    end
    # Burgers has identical fluxes along both axes, so paired diagonal speeds can also reproduce them.
    ctx = Dict{Symbol, Any}(:T => Float64, :D => 2, :M => 1, :Equation => BurgersEquation{2, Float64}())
    conf = Dict{Symbol, Any}(:indices => (1, 3), :epsilon => 1e-4, :velocities => ((2.0, -2.0), (2.0, -2.0)),
                            :interior_factor => 0.5)
    _, st = build_kinetic_system(conf, ctx)
    @test st.km(SVector(0.625, 0.375)) == SVector(1.0)
end

@testset "Gas-temperature diffuse walls can transfer heat" begin
    nodes, weights = velocity_grid(:uniform, 40, 8.0)
    eq = BGKEquation(Val(1), nodes, weights, 5 / 3, ConstantRelaxationTime(1.0))
    left, ok1 = equilibrium(eq, SVector(0.5, 0.2, 0.64))
    right, ok2 = equilibrium(eq, SVector(0.5, -0.2, 0.64))
    @test ok1 && ok2
    f = left + right
    wall = WallPoint(SVector(0.0), SVector(1.0), 0.0, SVector(0.0))
    ghost = DiffuseWall(:gas)(eq, f, wall)
    nv = num_velocities(eq)
    mass, energy = sum(1:nv) do i
        (v,), w = velocity_node(eq, i)
        g = v > 0 ? f : ghost
        w * v * SVector(g[i], v^2 / 2 * g[i] + g[i + nv])
    end
    @test abs(mass) <= 8eps(Float64)
    @test energy ≈ 0.01736 atol = 1e-5

    @test DiffuseWall(1.0; accommodation = 0)(eq, left, wall) != SlipWall()(eq, left, wall)
end
