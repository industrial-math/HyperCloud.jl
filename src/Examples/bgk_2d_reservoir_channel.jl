export bgk_2d_reservoir_channel

"""
    bgk_2d_reservoir_channel() -> SimulationConfig

Free-molecular (Knudsen) flow through a short channel between two reservoirs, the open-vessel counterpart of
[`bgk_2d_cavity`](@ref): diffuse walls left at the default closure with `:Wall_conservation => :auto`, which gives them
mirror hand-back next to open faces (HyperCloudCore >= 0.12.6). The wall mass balance is then exact to round-off and
the total mass changes only through the open faces, so at steady state the inflow equals the outflow.

- **Geometry:** the box `[0, 2] × [-0.6, 0.6]` with a wall of baffles (tag 5) at `0.8 ≤ x ≤ 1.2` that leaves a
  channel of width `a = 0.4` around `y = 0`; the reservoirs are the two chambers. Their far faces `x = 0` (tag 1) and
  `x = 2` (tag 2) are open, `FixedDirichlet()`: their ghosts keep the initial state there. The top and bottom
  (tags 3, 4) and the baffles are `diffuse_wall(1.0)`, so the channel walls meet the open faces' chambers at the
  baffle corners and the reservoir walls meet the open faces themselves.
- **Gas:** 2-D BGK with `γ = 2`, `6 × 6` velocity nodes on `[-5, 5]²`, `θ = 1`, and `τ = Inf` (collisionless,
  explicit `RK2`): the Knudsen limit, where the walls carry all the physics and the flow settles within a few transit
  times, without a collision solve (with collisions the same run is slower per step and takes longer to settle).
- **Data:** a smooth density ramp (`:s_riemann`, width 0.3, centred in the channel) from `ρ ≈ 0.54` at the left face
  to `ρ ≈ 0.46` at the right one, at rest. Start from smooth data: a density jump at a corner where an open face meets
  a hand-back wall can drive the emission factor out of its interval, and the run then stops with "emission factor
  would clip" (see the page [Walls and Moving Boundaries](@ref)).
- **Cloud:** a lattice with `a/h = 5` (`h = 0.08`, 376 particles), up to `tmax = 4`. On a lattice the plain-weight
  projection that `:auto` switches on is cheap (a few hundred rows); a jittered cloud needs it for the exact wall
  balance, at a cost that grows about quadratically with the rows (see `:Wall_conservation_max_rows`).

Measured (the test checks it): the net open-face flux, `dM/dt` from the `:bgk_mass` statistic (exactly in − out,
since the walls balance), relative to the inlet flux (the section flux `∫ ρu dy` averaged over five particle
columns in the left chamber) is `1.6e-4` at `t = 4` and `1.3e-5` at `t = 10`; it falls as the flow settles.

No reference solution; the method `RK2_handback` is RK2 with the scheme hand-back needs written out (MLS volumes,
MUSCL2 streamed, Rusanov, no MOOD), so the configuration also runs with `:Wall_conservation => :off`.
"""
function bgk_2d_reservoir_channel()
    a = 0.4    # channel width
    # the chambers [0, 0.8] and [1.2, 2] joined by the channel |y| < a/2 through the baffles (tag 5)
    shape = "Cuboid((T(0), T(-0.6)), (T(2), T(0.6))) - Tagged(Cuboid((T(0.8), T(-1.1)), (T(1.2), T($(-a / 2)))), 5) - " *
            "Tagged(Cuboid((T(0.8), T($(a / 2))), (T(1.2), T(1.1))), 5)"

    shared = Dict{Symbol, Any}(
        :PDE_name => :bgk,
        :PDE_D => 2,
        :PDE_gamma => 2.0,
        :PDE_Nv => 6,
        :PDE_vmax => 5.0,
        :PDE_tau => Inf,    # collisionless

        :sim_func_name => :run_simulation,
        :tmax => 4.0,
        :snapshots => 20,

        :Grid_domain => :shape,
        :Grid_shape => shape,
        :Grid_mins => (0.0, -0.6),
        :Grid_maxs => (2.0, 0.6),
        :Grid_Ns => (25, 15),    # h = 0.08, a/h = 5
        :Grid_periodic => false,
        :Grid_randomness_factor => (0.0, 0.0),    # a lattice: the plain-weight projection is cheap
        :Grid_seed => 1,
        :Grid_mover => :none,
        :Grid_volumes => :mls,
        # 1, 2: the far faces (open); 3, 4: bottom and top; 5: the baffles
        :Grid_bc => Dict{Int, AbstractBoundaryCondition}(1 => FixedDirichlet(), 2 => FixedDirichlet(),
                                                         3 => diffuse_wall(1.0), 4 => diffuse_wall(1.0),
                                                         5 => diffuse_wall(1.0)),

        :Weight_name => :exponential,
        :Weight_alpha => 1.0,
        :Weight_range => 2.5,

        # a smooth ramp, conservative (ρ, ρu, ρv, E) with θ = 1; the far faces' ghosts keep its values there
        :IC_name => :s_riemann,
        :IC_uL => (0.55, 0.0, 0.0, 0.55),
        :IC_uR => (0.45, 0.0, 0.0, 0.45),
        :IC_p0 => (1.0, 0.0),
        :IC_n => (1.0, 0.0),
        :IC_width => 0.3,

        # Hand-back on the walls next to the open faces (and the plain-weight projection)
        :Wall_conservation => :auto,
        :Time_CFL => 0.35,
    )

    methods = Dict{Symbol, Dict{Symbol, Any}}(
        # the scheme hand-back needs, written out (`:auto` would set the same where they are missing, so the
        # configuration also runs with `:Wall_conservation => :off`, with mirror-only walls, for comparison)
        :RK2_handback => Dict(:Time_stepper => :RK2, :Scheme_name => :MUSCL, :Scheme_order => 2, :Scheme_streamed => true,
                              :Flux_name => :Rusanov, :Limiter_name => :none, :MOOD_criterion => :none),
    )

    return SimulationConfig(shared, methods, [:RK2_handback])
end
