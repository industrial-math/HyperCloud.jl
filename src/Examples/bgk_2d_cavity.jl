export bgk_2d_cavity

"""
    bgk_2d_cavity() -> SimulationConfig

A closed lid-driven square cavity for the discrete-velocity BGK model, set up the recommended way for a closed vessel:
diffuse walls left at the default closure and `:Wall_conservation => :auto`, which gives them mirror hand-back and
keeps the mass of the cavity to round-off (see [Wall conservation](@ref)).

- **Gas:** 2-D BGK with `γ = 2` (a monatomic gas in a 2-D velocity space) on a uniform `8 × 8` velocity grid on
  `[-5, 5]²`, at rest with `ρ = 1`, `θ = p/ρ = 1`. The relaxation time `τ = 0.05` gives a Knudsen number
  `Kn ≈ τ √θ / L = 0.05` on the side `L = 1`: the slip / early transition regime, where the wall model matters (slip and
  temperature jumps at the walls) but the collisions still act within the run, so the flow is neither free molecular
  nor Navier–Stokes, and the IMEX stepper (`ARS222`, implicit collision) can take the transport time step.
- **Walls:** `diffuse_wall(1.0)` on all four sides (full accommodation at the gas temperature). The lid (tag 4,
  `y = 1`) is a static wall with the prescribed tangential velocity `(0.1, 0)`: it emits the wall Maxwellian at that
  velocity, the geometry does not move (see "Prescribed wall velocity is not wall motion" on the page
  [Walls and Moving Boundaries](@ref)). The lid speed `0.1` is a Mach number of `0.1 / √(γθ) ≈ 0.07`: the low-Mach
  cavity, a recirculating vortex driven by the lid shear, without compressibility effects dominating.
- **Conservation:** `:Wall_conservation => :auto` resolves to hand-back on all four walls and projects the plain
  weights (`:Scheme_conservative_plain_weights`). The scheme hand-back needs (`:Grid_volumes => :mls`, MUSCL2
  streamed, Rusanov, no MOOD) is written out; the switch would set these keys where they are missing. The run stores
  `:bgk_mass` and `:bgk_mass_drift` and logs the drift at the end: `-5e-14` here (measured; round-off, it grows slowly
  with the number of steps).
- **Cloud:** a `20 × 20` lattice (`:Grid_randomness_factor => (0, 0)`), up to `tmax = 1` (the lid vortex forms;
  reaching the steady state takes a few viscous times `L²/(τθ)`, longer). On a lattice the plain
  pairs are reciprocal and the projection costs almost nothing (a few hundred rows). A jittered cloud also keeps
  the mass to round-off under `:auto`, but only through the projection, whose cost grows about quadratically with the
  rows (seconds at 1e4 rows, minutes at 1e5; see `:Wall_conservation_max_rows`): keep production clouds on a lattice
  where the geometry allows it.

No reference solution; the method is `ARS222_handback`. With `:Wall_conservation => :off` the same configuration runs
with mirror-only walls, whose mass drifts.
"""
function bgk_2d_cavity()
    lid_speed = 0.1
    rest = (1.0, 0.0, 0.0, 1.0)    # conservative (ρ, ρu, ρv, E): ρ = 1, at rest, p = (γ - 1) E = 1

    shared = Dict{Symbol, Any}(
        :PDE_name => :bgk,
        :PDE_D => 2,
        :PDE_gamma => 2.0,
        :PDE_Nv => 8,
        :PDE_vmax => 5.0,
        :PDE_tau => 0.05,

        :sim_func_name => :run_simulation,
        :tmax => 1.0,
        :snapshots => 20,

        :Grid_domain => :rectangular,
        :Grid_mins => (0.0, 0.0),
        :Grid_maxs => (1.0, 1.0),
        :Grid_Ns => (20, 20),
        :Grid_periodic => (false, false),
        :Grid_randomness_factor => (0.0, 0.0),    # a lattice: the plain-weight projection is cheap
        :Grid_seed => 1,
        :Grid_mover => :none,
        :Grid_volumes => :mls,
        # tags of the rectangle: 1 x = 0, 2 x = 1, 3 y = 0, 4 y = 1 (the lid)
        :Grid_bc => Dict{Int, AbstractBoundaryCondition}(1 => diffuse_wall(1.0), 2 => diffuse_wall(1.0),
                                                         3 => diffuse_wall(1.0),
                                                         4 => diffuse_wall(1.0; velocity = (lid_speed, 0.0))),

        :Weight_name => :exponential,
        :Weight_alpha => 1.0,
        :Weight_range => 2.5,

        :IC_name => :riemann,
        :IC_uL => rest,
        :IC_uR => rest,
        :IC_p0 => (0.5, 0.5),
        :IC_n => (1.0, 0.0),

        # Closed vessel: mirror hand-back on every wall, mass to round-off (and the plain-weight projection)
        :Wall_conservation => :auto,
        :Time_CFL => 0.35,
    )

    methods = Dict{Symbol, Dict{Symbol, Any}}(
        # the scheme hand-back needs, written out (`:auto` would set the same where they are missing, so the
        # configuration also runs with `:Wall_conservation => :off`, with mirror-only walls, for comparison)
        :ARS222_handback => Dict(:Time_stepper => :ARS222, :Scheme_name => :MUSCL, :Scheme_order => 2, :Scheme_streamed => true,
                                 :Flux_name => :Rusanov, :Limiter_name => :none, :MOOD_criterion => :none),
    )

    return SimulationConfig(shared, methods, [:ARS222_handback])
end
