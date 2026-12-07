# Verification

What HyperCloud's physics was measured to do: the walls and moving boundaries of the Euler and BGK models and the BGK
collision terms. The measurements of the numerical methods (CFL limits, boundary conditions, wall faces, the MOOD
criteria, the Lagrangian frame), most of them run with HyperCloud's equations, are on HyperCloudCore's
[Verification](https://www.industrial-mathematics.org/HyperCloudCore.jl/dev/verification/) page, which its method pages
link to. Run times are on the [Benchmarks](@ref) page.

## Walls and moving boundaries: measurements

The conditions of [Walls and Moving Boundaries](@ref).

- **Euler, shock reflection** (gas at `u = 1` against a slip wall, `MUSCL2 VK`, 200 particles, `t = 0.3`): the plateau behind the reflected shock is `ρ = 2.0774`, `p = 2.9267`, `u = 4·10⁻⁴` against the Rankine–Hugoniot state `2.0792`, `2.9266`, `0` (`p` within `10⁻⁴`, `ρ` within `2·10⁻³`).
- **Euler, piston** (`w = 0.5` into a gas at rest, 300 particles over `[0, 1.5]`, `t = 0.3`; the example [`euler_1d_piston`](@ref)): `ρ = 1.4895`, `u = −0.5000`, `p = 1.7602` against `1.4899`, `−0.5`, `1.7603`, and the first particle stays within one spacing of the face.
- **BGK, equilibrium**: a gas in equilibrium between diffuse walls at its temperature (also specular walls, or an accommodation of 0.5) stays in equilibrium to `2·10⁻¹⁶`: the discrete flux balance of the diffuse wall is exact on the symmetric velocity grid. The same holds next to a curved wall (a gas at rest in a disc, 24² particles, 8² velocities, `t = 0.1`): `2·10⁻¹⁵` for both walls (the specular wall used to take the nearest velocity node off the axes, which drifted by 9 %).
- **BGK, specular reflection off the node grid** (an equilibrium at `u = (0.2, −0.1)`, 12² velocities, oblique normals): zero mass flux through the wall to round-off, density, velocity and energy of the reflected state within `2·10⁻⁴` (exact for the diagonal, which permutes the nodes); a moving wall reflects `u' = 2w − u` and a grid centred off the wall velocity (`:PDE_vcenter`) no longer lets mass through.
- **BGK, hot wall** (`θ_w = 2` on a gas at `θ = 1`, `τ = 10⁻²`, `t = 0.5`): the temperature next to the wall reaches 1.82 / 1.85 / 1.87 for 50 / 100 / 200 particles (a temperature jump remains at this Knudsen number); the mass of the gas (trapezoid rule) changes by 0.70 / 0.36 / 0.19 % (0.10 % at 400 particles: order 0.9), against `−3.9·10⁻⁵` for specular walls on a gas with a pressure jump (second order). The zero-flux condition holds for the ghost state along the wall's normal at its wall point, but the flux through a pair of an interior particle with a ghost has the pair's own direction and weight, so a diffuse wall with the ghost states alone conserves mass at first order only. `diffuse_wall(θ_w; conservative = true)` closes the wall pair by pair instead (["Conservative walls"](@ref "Walls and Moving Boundaries"); HyperCloudCore's Wall Faces page has this tube with and without the option).
- **BGK, piston** (`τ = 10⁻⁴`, isothermal diffuse face at the gas temperature, 300 particles): the plateau is within 1 % of the Euler Rankine–Hugoniot state (`ρ = 1.482`, `p = 1.747`, `u = −0.493`); the isothermal face adds a thin thermal layer that the Euler plateau does not have.
- **BGK, free slab** (a tube `[0, 2]` with slip walls, a slab `[0.9, 1.1]` of mass 1 between a gas at `p = 1` and one at `p = 0.5`, `γ = 3`, `τ = 10⁻³`, 200 particles, 32 velocities): the first load is `p_L − p_R = 0.5` to twelve digits and the first step's velocity `Δt F / M`; until the waves reach the ends the momentum of gas and slab grows at the rate `0.5` that the end walls exert (0.152 at `t = 0.3` for 0.150), and their energy stays within `5·10⁻⁴` (0.67521 at the start, between 0.67497 and 0.67567 after; the sweep of the receding and advancing faces is not conservative). The block form gives the same trajectory to `10⁻¹⁰`.
- **Euler, free piston** closing a tube: the first load is the pressure exactly, and it falls as the gas expands behind the receding piston.
- **BGK mixture, a body at rest** (a disc in a box of a two-species mixture at rest, 16² particles, 8² velocities per species, block form, `diffuse_wall(:gas)` on the disc): force and torque stay below `10⁻⁹` of the pressure, the body and the gas at rest to `10⁻⁹`. The L-shaped body of Tiwari, Klar and Russo in the He–Ar lid-driven cavity (40² particles, 12² velocities, block width 8): mass 0.70512 (`10 ρ |S|`), centre `(0.525, 0.475)`, a force of `4·10⁻¹⁵` while the gas is at rest.
- **A wall at the gas temperature**: a gas at `θ = 1.7` between `diffuse_wall(:gas)` walls stays in equilibrium to `10⁻¹¹` (standard and block form, single gas and mixture); between walls at `θ = 1` it cools.
- **Slip wall at accelerating, rotating and curved walls** ([`SlipWall`](@ref)): an oscillating piston 0.18 % of the
  wave amplitude at 2400 particles (first order with the even mirror); a disc spinning in a gas at rest keeps it at rest
  to 1e-15 (the material acceleration alone stirred it by 1 %); the potential vortex between static circles, L1 error of
  ρ 1.6e-3 / 6.8e-4 / 2.1e-4 for N = 50 / 100 / 200 (order 1.3–1.7; 1.2e-2 / 6.2e-3 / 3.5e-3 with the even mirror) and
  the near-wall velocity error eight times smaller.
- **Diffuse wall balanced at the wall point** ([`DiffuseWall`](@ref)): the 1-D tube between a cold gas and warm walls at
  N = 50/100/200/400 loses 7.0e-3/3.6e-3/1.9e-3/9.8e-4 of the mass, against 1.15e-2/7.1e-3/4.2e-3/2.4e-3 when the
  returning density was balanced at the ghost's mirror point.
- **Conservative walls in the lid-driven cavity** (`diffuse_wall(…; conservative = true)`, a single gas,
  ``\Delta x = 1/40``, the free L body's wall `:gas`; the runs with the body are on HyperCloudCore's Wall Faces page):
  the same cavity without the body changes the mass of the gas by +0.28 % / +0.63 % at t = 1 / 2 with the ghost states
  and by −0.028 % / −0.066 % with the option (on a lattice: 4e-14), the scheme's pair defects in the bulk of the jittered
  cloud.

## BGK models

- **Mixture collision** ([`MixtureRelaxation`](@ref)): the species densities, total momentum and energy are kept to round-off per step and over a periodic run; a one-species mixture reproduces `BGKRelaxation` with ``\tau = \varepsilon/(\lambda n)`` to round-off, and two identical species with equal states are the two halves of that single gas (also over a run, with ``\tau = \mu/\rho``, ``\mu = \varepsilon/\lambda``).
- **`:MOOD_relative_wall` on the hot-wall tube**: on the ghost states alone the share lets the wall feed the gas (the
  hot-wall tube above gains 7.5e-3 instead of 6.2e-3 with it); between conservative walls it changes nothing (−3e-6
  either way).
