# Walls and Moving Boundaries

HyperCloudCore treats a boundary through ghost particles: a [`MirrorBC`](@extref HyperCloudCore HyperCloudCore.MirrorBC) evaluates the interior solution at a ghost's mirror point behind the wall and hands that state, with the wall's normal, position and velocity ([`WallPoint`](@extref HyperCloudCore HyperCloudCore.WallPoint)), to an *operator* that turns it into the ghost state. HyperCloud supplies the operators of the physical walls; the geometry (shapes, normals, moving pieces) lives in HyperCloudCore ([Geometric Domains](@extref HyperCloudCore Geometric-Domains), [Moving Boundaries](@extref HyperCloudCore Moving-Boundaries)).

| Condition | Equation | Ghost state |
|:--|:--|:--|
| `slip_wall()` (`MirrorBC(SlipWall())`) | Euler | density of the mirrored state, velocity reflected relative to the wall: `u' = u − 2 ((u − w)·n) n`, pressure with the gradient of an accelerating wall: `p' = p − 2 d ρ (n·a)` |
| `slip_wall()` | BGK, BGK mixture (species by species) | specular reflection `f'(v) = f(v − 2 ((v − w)·n) n)`: an exact node flip for a wall along an axis whose normal velocity is the grid centre; otherwise the equilibrium of the reflected state plus the interpolated non-equilibrium part, with zero mass flux through the wall |
| `diffuse_wall(θ_w; velocity, accommodation)` (`MirrorBC(DiffuseWall(…))`) | BGK, BGK mixture (species by species: `θ_w` is the thermodynamic wall temperature, species `s` is emitted at `k_B θ_w / m_s`) | velocities out of the wall: the discrete Maxwellian at `θ_w` and the wall velocity, with the density that returns the incident mass flux; velocities into the wall: the mirrored interior values. `accommodation < 1` mixes in the specular reflection |
| `diffuse_wall(:gas; velocity, accommodation)` | BGK, BGK mixture | the same with the temperature of the gas at the wall point instead of a wall temperature (for a mixture its thermodynamic temperature, `n_dof n k_B T = 2 (E − ρ |U|² / 2)`): a wall that exchanges momentum but, on average, no heat; the surface of a body whose temperature is not prescribed |

**First-order wall pairs.** `diffuse_wall(θ_w; first_order = true)` lets the wall's ghosts take part at first order (HyperCloudCore's `boundary_order`). With the MOOD strategy `EPD1` every pair of an interior particle with a ghost of the wall is then first order, whatever MOOD decides for the interior; without MOOD the ghost side of the pair is piecewise constant. The emitted half of a diffuse wall's ghost state jumps against the gas wherever the two are not in equilibrium, and the second-order reconstruction of the wall pairs across that jump is the scheme's flux through the wall, which is neither bounded nor conservative. A limiter or a strict MOOD criterion hides that (the particles next to the wall are lowered all the time); a criterion that leaves them alone does not: on the He–Ar orifice (see [MOOD for a kinetic model](@ref)) `:K` with `EPD1` and a share for rough components at boundaries gained 5.5 % of helium in the vessel, with densities 15 % above the initial one, and with first-order wall pairs it stays inside the initial density. It is no cure for the wall's own mass defect: on that orifice the vessel loses 0.95 % of its helium with the limiter, 1.4 % with the limiter on first-order wall pairs and 2.1 % with MOOD on them. On the hot-wall tube below, without a limiter, the mass the wall lets through halves (6.97e-3 → 3.85e-3 at 50 particles, 3.60e-3 → 1.92e-3 at 100; with the VK limiter 3.2e-3 and 3.7e-3). Use it with `EPD1` (or without MOOD): `EPD2` takes the lowest order within the stencils of both particles of a pair, which makes the whole layer within the stencil radius of the wall first order.

Ghosts behind the corners and edges of a box are reflected in the face whose tag they carry (HyperCloudCore's ghost geometry), so a uniform flow along slip walls survives the corners with an inflow and an outflow exactly. All of them need a shape-based domain (`:Grid_domain => :rectangular`, `:spherical` or `:shape`); the walls of a box are tagged `2d − 1` / `2d` per axis, so `:Grid_bc => Dict(1 => FixedDirichlet(), 2 => slip_wall())` is a tube with an inflow on the left and a wall on the right. `degree` and `bounded` of the underlying `MirrorBC` are keyword arguments of both constructors.

## Moving walls

A `Moving` piece of the shape carries its ghosts along and the cloud makes way for it (HyperCloudCore places the ghosts at every stage time and sweeps the interior after every step). The wall velocity, acceleration, spin and curvature reach the operators through the `WallPoint`: the slip wall reflects the normal velocity relative to the wall, and at an accelerating, rotating or curved wall gives the mirrored state the normal momentum of the fluid along the wall, `∂p/∂n = −ρ (n·a + 2 n·Ω(u − w) − u_t·H u_t)`, with the tangential velocity of an irrotational flow (see [`SlipWall`](@ref); the even mirror, `∂p/∂n = 0`, left a first-order error next to an oscillating piston and at static curved walls, and the material acceleration alone stirred a gas at rest around a spinning disc); the diffuse wall emits at the wall velocity. A piston driven into a gas at rest:

```julia
piston = Moving(Tagged(HalfSpace((1.0,), (1.0,)), 2), translating((-0.5,)))   # face at x = 1 − 0.5 t
tube   = intersect(Tagged(Cuboid((0.0,), (1.5,)), 1), piston)                  # the canvas reaches beyond the face
params[:Grid_domain] = :shape
params[:Grid_shape]  = tube
params[:Grid_mins], params[:Grid_maxs] = (0.0,), (1.5,)
params[:Grid_bc]     = Dict(1 => slip_wall(), 2 => slip_wall())
```

The canvas must reach beyond a moving face: a face on the end of the canvas shares its ghosts with the static wall there, and the grid refuses it. Keep the step below a quarter spacing per step for the piece (`|w| Δt ≤ Δx / 4`; the CFL number does not see the wall speed).

**Caching.** The motion of a `Moving` piece is a function, and the parameter hash reduces functions to `"Closure"`: two runs that differ only in the motion of a shape instance share one cache file, and the second returns the first's result. Give the shape as a string of code instead, which the hash sees in full and in which `T` is the run's float type (so it works in Float32 too); [`euler_1d_piston`](@ref) does this:

```julia
params[:Grid_shape] = "intersect(Tagged(Cuboid((T(0),), (T(1.5),)), 1), Moving(Tagged(HalfSpace((T(1),), (T(1),)), 2), translating((-T(0.5),))))"
```

The runners check the wall operators before the first step: an operator without a method for the equation (`SlipWall` on linear advection, `DiffuseWall` on Euler) or a sliding velocity of the wrong length is an `ArgumentError` naming the boundary tag, not a `MethodError` from inside the kernel.

## Free bodies

`free_body(shape; density, …)` in the place of a `Moving(shape, motion)` makes the piece a free rigid body (HyperCloudCore, [Free bodies](@extref HyperCloudCore Free-bodies)): the time stepper integrates its motion from the force and the torque the gas exerts on it, and the gas sees the moving wall through the conditions as above. HyperCloud supplies the load:

| Equation | moments fitted at the body's surface | traction on the wall |
|:--|:--|:--|
| Euler | the conserved state | the pressure along the normal, `p n` |
| BGK | `ρ`, `ρu`, `Π_ab = ∫ v_a v_b f dv` | the momentum flux in the frame of the wall, `φ n` with `φ = Π − w ⊗ ρu − ρu ⊗ w + ρ w ⊗ w` |
| BGK mixture | the same, summed over the species with their masses | `φ n` with `φ_ab = Σ_s m_s ∫ (v_a − w_a)(v_b − w_b) f_s dv` |

The kinetic traction is the momentum the molecules hand to a wall that neither absorbs nor emits mass, the stress tensor relative to the wall of Tiwari, Klar and Russo; for the Chu-reduced distribution its in-plane part is a moment of `f` alone. Both forms of the BGK models have it (the block form adds the moments of a particle over its blocks in a kernel).

```julia
L = "union(Cuboid((T(0.4), T(0.35)), (T(0.6), T(0.45))), Cuboid((T(0.5), T(0.45)), (T(0.6), T(0.65))))"
params[:Grid_domain] = :shape
params[:Grid_shape]  = "Cuboid((T(0), T(0)), (T(1), T(1))) - free_body(Tagged($L, 5); density = 17.6, clearance = 0.025, " *
                       "contact = PointRepulsion(2e-4, 0.1; range = 0.0875))"
params[:Grid_bc]     = Dict(1 => diffuse_wall(300.0), 2 => diffuse_wall(300.0), 3 => diffuse_wall(300.0),
                            4 => diffuse_wall(300.0; velocity = (1.0, 0.0)),      # the lid
                            5 => diffuse_wall(:gas))                               # the body: at the temperature of the gas
```

Give the shape as a string, as for a `Moving` piece: the body's parameters are then part of the parameter hash. The run stores the body's state at every snapshot as statistics ([`HyperCloud.BODY_STATISTICS`](@ref): `:body_x`, `:body_y`, `:body_angle`, `:body_vx`, …, `:body_force`, `:body_torque`, `:body_contact`; a second body's as `:body2_x`, …) and the trajectory of every time step in the metadata (`sim.metadata[:bodies]`: `:time`, `:center`, `:angle`, `:velocity`, `:angular_velocity`, `:force`, `:torque`, `:contact_force` per step, with the body's `:mass`, `:inertia` and `:center_of_mass`). A checkpoint holds the trajectory, so a resumed run continues it.

The body is advanced once per step with the load of the step's start (the semi-implicit Euler method, as the first-order scheme of Tiwari, Klar and Russo); `clearance` and the contact model `PointRepulsion(C_r, l_r; range)` keep it off the other walls, which the gas of an Eulerian cloud does not. Free bodies run on one device (not with `:PDE_devices`), like every moving piece.

## What was measured

- **Euler, shock reflection** (gas at `u = 1` against a slip wall, `MUSCL2 VK`, 200 particles, `t = 0.3`): the plateau behind the reflected shock is `ρ = 2.0774`, `p = 2.9267`, `u = 4·10⁻⁴` against the Rankine–Hugoniot state `2.0792`, `2.9266`, `0` (`p` within `10⁻⁴`, `ρ` within `2·10⁻³`).
- **Euler, piston** (`w = 0.5` into a gas at rest, 300 particles over `[0, 1.5]`, `t = 0.3`; the example [`euler_1d_piston`](@ref)): `ρ = 1.4895`, `u = −0.5000`, `p = 1.7602` against `1.4899`, `−0.5`, `1.7603`, and the first particle stays within one spacing of the face.
- **BGK, equilibrium**: a gas in equilibrium between diffuse walls at its temperature (also specular walls, or an accommodation of 0.5) stays in equilibrium to `2·10⁻¹⁶`: the discrete flux balance of the diffuse wall is exact on the symmetric velocity grid. The same holds next to a curved wall (a gas at rest in a disc, 24² particles, 8² velocities, `t = 0.1`): `2·10⁻¹⁵` for both walls (the specular wall used to take the nearest velocity node off the axes, which drifted by 9 %).
- **BGK, specular reflection off the node grid** (an equilibrium at `u = (0.2, −0.1)`, 12² velocities, oblique normals): zero mass flux through the wall to round-off, density, velocity and energy of the reflected state within `2·10⁻⁴` (exact for the diagonal, which permutes the nodes); a moving wall reflects `u' = 2w − u` and a grid centred off the wall velocity (`:PDE_vcenter`) no longer lets mass through.
- **BGK, hot wall** (`θ_w = 2` on a gas at `θ = 1`, `τ = 10⁻²`, `t = 0.5`): the temperature next to the wall reaches 1.83 / 1.86 / 1.87 for 50 / 100 / 200 particles (a temperature jump remains at this Knudsen number); the mass of the gas (trapezoid rule) changes by 1.15 / 0.71 / 0.42 % (0.24 % at 400 particles: order 0.7–0.8), against `−3.9·10⁻⁵` for specular walls on a gas with a pressure jump (second order). The zero-flux condition holds for the ghost state, but the scheme's flux through the wall comes from a reconstruction across the half-range jump of the ghost, so a diffuse wall conserves mass at first order only; exact conservation would need a flux-form wall.
- **BGK, piston** (`τ = 10⁻⁴`, isothermal diffuse face at the gas temperature, 300 particles): the plateau is within 1 % of the Euler Rankine–Hugoniot state (`ρ = 1.482`, `p = 1.747`, `u = −0.493`); the isothermal face adds a thin thermal layer that the Euler plateau does not have.
- **BGK, free slab** (a tube `[0, 2]` with slip walls, a slab `[0.9, 1.1]` of mass 1 between a gas at `p = 1` and one at `p = 0.5`, `γ = 3`, `τ = 10⁻³`, 200 particles, 32 velocities): the first load is `p_L − p_R = 0.5` to twelve digits and the first step's velocity `Δt F / M`; until the waves reach the ends the momentum of gas and slab grows at the rate `0.5` that the end walls exert (0.152 at `t = 0.3` for 0.150), and their energy stays within `5·10⁻⁴` (0.67521 at the start, between 0.67497 and 0.67567 after; the sweep of the receding and advancing faces is not conservative). The block form gives the same trajectory to `10⁻¹⁰`.
- **Euler, free piston** closing a tube: the first load is the pressure exactly, and it falls as the gas expands behind the receding piston.
- **BGK mixture, a body at rest** (a disc in a box of a two-species mixture at rest, 16² particles, 8² velocities per species, block form, `diffuse_wall(:gas)` on the disc): force and torque stay below `10⁻⁹` of the pressure, the body and the gas at rest to `10⁻⁹`. The L-shaped body of Tiwari, Klar and Russo in the He–Ar lid-driven cavity (40² particles, 12² velocities, block width 8): mass 0.70512 (`10 ρ |S|`), centre `(0.525, 0.475)`, a force of `4·10⁻¹⁵` while the gas is at rest, 0.8 s per step on 6 CPU threads.
- **A wall at the gas temperature**: a gas at `θ = 1.7` between `diffuse_wall(:gas)` walls stays in equilibrium to `10⁻¹¹` (standard and block form, single gas and mixture); between walls at `θ = 1` it cools.

## API

```@docs
SlipWall
DiffuseWall
slip_wall
diffuse_wall
HyperCloud.BODY_STATISTICS
HyperCloudCore.stress_moments(::EulerEquation{D, M, T, <:Conservative}, ::State{M, T}) where {D, M, T}
HyperCloudCore.stress_moments(::BGKEquation{D, M, T, NV1, NV}, ::State{M, T}) where {D, M, T, NV1, NV}
euler_1d_piston
exact_piston
```
