# Walls and Moving Boundaries

## Which wall closure?

A diffuse wall can be closed in three ways, and the default (mirror-only) gives no mass balance at the wall. Two
different things are meant by "conservative" below: the **wall's mass balance** (what a closing wall takes from the
gas it returns, measured with the grid's volumes), and the **total mass** of the gas, which stays constant only if
every boundary of the vessel is closed and nothing flows in or out. The runners warn when a set-up is one of the
traps below; they do not change it. The rows after the first are the manual recipe for experts: the run key
`:Wall_conservation` chooses among them and sets their keys.

| Case | Closure | Mass | Tangential wall momentum |
|:--|:--|:--|:--|
| **Any BGK run with diffuse walls that should conserve mass (recommended)** | `:Wall_conservation => :auto` with `diffuse_wall(Tw)` walls: hand-back where the run allows it, otherwise the pair closure or mirror-only with a log line giving the reason; the set-up keys set, the plain weights projected up to `:Wall_conservation_max_rows` rows (above it hand-back runs with unprojected plain weights and measures their defect: a warning where plain pairs are not reciprocal, as on jittered clouds, which then leak mass through them; an info line with the measured defect where they are, as on lattices). `:strict`: hand-back with projected plain weights (no row limit) or an error, no fallback. Walls with an explicit closure and walls on unused tags stay as given (see [Wall conservation](@ref)) | as the closure it picks (hand-back: round-off in closed static vessels when the plain pairs are reciprocal, i.e. projected or on a lattice; a jittered cloud above the row limit can leak through the unprojected plain pairs; with open faces the wall balance); the summary line says which, and the run logs its mass drift and stores `:bgk_mass` (when the volumes are stored) | as the closure it picks |
| Single-gas BGK, static geometry, no shocks: a closed vessel, or a channel with open faces (`FixedDirichlet()`, `OutflowBC()`) | `diffuse_wall(Tw; conservative = :mirror_handback)` on **every** active wall tag; the other active tags may be open faces | wall balance every stage; in the measured closed static cases the total mass changed at round-off, and with open faces the total mass rate equals the signed flux through the open faces' ghost slots to round-off. Where an open face meets a wall, start from smooth data (see "Mirror transport with residual hand-back") | that of mirror walls |
| Mixtures, moving or free walls, split devices, shocks with MOOD, `:Boundary_open_flow`, when the wall balance is wanted | `diffuse_wall(Tw; conservative = true)` (pair closure) | enforces the local wall balance pair by pair, subject to the closure's assumptions; the total mass of an open channel changes by its inflow and outflow, and at moving walls the balance is not exact (see "Moving walls and free bodies") | **wrong** for gas flowing along the wall, also at a wall at rest: not the recommended conservative choice for flow along walls (see "Known limitation: tangential flow along pair-closed walls") |
| Prescribed tangential wall velocity on fixed geometry (a lid, a rotating cylinder) | hand-back, or `:Flux_shared_wall_tags` on flat faces of a fixed box, or mirror-only | hand-back and shared faces: wall balance; mirror-only: none | hand-back, shared faces and mirror-only: close to the reference in the measured channel; pair closure: can mispredict the wall shear (too low in the measured fixed-geometry channel and annuli) |
| No mass balance needed | `diffuse_wall(Tw)` (mirror-only, `conservative = false`) | no wall balance: a closed vessel **can leak** | close to the reference in the measured channel |

What the runner **enforces** (it refuses the run otherwise), per closure:

- **Hand-back:** `:PDE_name => :bgk` (no mixtures); every active tag is a hand-back wall or an open face
  (`FixedDirichlet()`, `OutflowBC()`), with at least one hand-back wall (pair-closed, mirror-only and slip walls and
  any other condition are refused); each hand-back wall has full accommodation and a fixed, finite, positive
  temperature (no `:gas`); a constant `velocity` must be tangential at every normal of its tag (a `velocity_field` is
  allowed); `:Grid_volumes => :mls`; `:Scheme_name => :MUSCL`, `:Scheme_order => 2`, `:Scheme_streamed => true`;
  `:Flux_name => :Rusanov` or `:AlignedRusanov`; MOOD disabled; `:Grid_mover => :none`, no moving or free geometry;
  `:Adapt_enabled => false`; no `:Boundary_open_flow`; `:Flux_shared_wall_tags` empty; one device (no
  `:PDE_devices` split).
- **Pair closure:** wall faces run only in a MUSCL scheme (Upwind is refused; Central falls back to ordinary ghost
  walls with a warning; WENO refuses BGK before that); a `velocity_field` needs a prescribed wall temperature; on a
  state split over devices, static faces with a prescribed temperature and no `:Flux_shared_wall_tags`.
- **Shared faces** (`:Flux_shared_wall_tags`): MUSCL, a static 2-D or 3-D Cuboid with its standard face tags, closing
  walls on the selected faces, no wall velocity field and no `:gas` closing face anywhere in the conditions, one
  device (see "Shared wall density and conservative interior weights").
- **Plain weights** (`:Scheme_conservative_plain_weights`, optional, checked only when enabled): MUSCL order 1 or 2,
  streamed, not with first-order moment correction, a static grid, no adaptivity.
- **Mirror-only:** nothing beyond the wall's own arguments.

**Recommended, not enforced:** `:Grid_volumes => :mls` with the pair closure (the runner warns with Shepard volumes);
plain weights on jittered static clouds with a closing wall; one closure on every wall that bounds the gas (the runner
warns for pair-closed next to mirror-only tags). A prescribed `velocity_field` is projected onto the tangent plane, not
rejected for a normal component.

- **`conservative = true` is the closure for mixtures, moving walls and the other cases hand-back refuses, not for
  flow along walls.** For a channel with open faces and static walls use hand-back (above). It
  enforces the local wall mass balance subject to the closure's assumptions, so a run can look healthy, but its
  tangential momentum exchange is wrong. In an operator
  test (the exact free-molecular Couette state of the discrete model fed to the wall operator at a/h = 10, 20 and 40),
  it took about 39 % more tangential momentum at a wall at rest than the exact wall shear, the same at every a/h and
  linear in the drift speed over the tested range. In a free-molecular annulus (radii 0.5 and 1, inner wall speed
  0.04, 16 velocity nodes per axis, lattice cloud, MLS volumes, plain weights) the bulk torque was 8.08 % low with
  25 cells across the gap and 14.72 % low with 50.
- **Mirror-only walls can leak.** They have no discrete wall mass balance, so a closed vessel need not keep its
  content. Mixing pair-closed and mirror-only tags opens
  the vessel again: use one closure on every wall that bounds the gas (the runner refuses hand-back next to other
  walls and warns for pair-closed or shared planar tags next to mirror-only tags).
- **`:Scheme_conservative_plain_weights` alone does not enforce the wall mass balance.** It makes the interior pairs
  antisymmetric; the wall balance comes from a closing wall. With mirror-only walls it can make things worse: in a
  free-molecular channel between two reservoirs (a/h = 10, 16 velocity nodes per axis), the imbalance of the moment
  fluxes at the inlet and the outlet went from 14.4 % to 6.4 % with plain weights for channel length 1, but from
  19.3 % to 42.0 % for length 5.
- **Closing walls need `:Grid_volumes => :mls`.** The wall mass budget uses the grid's selected volumes. A Shepard
  volume (the default) gives a particle on a wall a whole cell, so the sum the closure balances is not the physical
  mass (the hand-back closure refuses Shepard volumes, the pair closure warns).

Sections below describe each closure in detail.

HyperCloudCore treats a boundary through ghost particles: a [`MirrorBC`](@extref HyperCloudCore HyperCloudCore.MirrorBC) evaluates the interior solution at a ghost's mirror point behind the wall and hands that state, with the wall's normal, position and velocity ([`WallPoint`](@extref HyperCloudCore HyperCloudCore.WallPoint)), to an *operator* that turns it into the ghost state. HyperCloud supplies the operators of the physical walls; the geometry (shapes, normals, moving pieces) lives in HyperCloudCore ([Geometric Domains](@extref HyperCloudCore Geometric-Domains), [Moving Boundaries](@extref HyperCloudCore Moving-Boundaries)).

| Condition | Equation | Ghost state |
|:--|:--|:--|
| `slip_wall()` (`MirrorBC(SlipWall())`) | Euler | velocity reflected relative to the wall, `u' = u − 2 ((u − w)·n) n`, with the density and the pressure of the mirrored state at a flat wall at rest or in uniform motion. At an accelerating, rotating or curved wall the pressure follows the normal momentum of the fluid along the wall, `p' = p exp(2 d ∂p/∂n / p)` with the ghost's wall distance `d`, `∂p/∂n = −ρ (n·a + 2 n·Ω(u − w) − u_t·H u_t)` and the exponent bounded to ±1/2, the density follows isentropically, `ρ' = ρ (p'/p)^(1/γ)`, and the tangential velocity relative to the wall becomes `u_t − 2 d (H u_t − P_t(Ωᵀ n))`, the correction bounded by half the relative tangential speed (see "Moving walls" below and [`SlipWall`](@ref)) |
| `slip_wall()` | BGK, BGK mixture (species by species) | specular reflection `f'(v) = f(v − 2 ((v − w)·n) n)`: an exact node flip for a wall along an axis whose normal velocity is the grid centre; otherwise the equilibrium of the reflected state plus the interpolated non-equilibrium part, with zero mass flux through the wall |
| `diffuse_wall(θ_w; velocity, accommodation)` (`MirrorBC(DiffuseWall(…))`) | BGK, BGK mixture (species by species: `θ_w` is the thermodynamic wall temperature, species `s` is emitted at `k_B θ_w / m_s`) | velocities out of the wall: the discrete Maxwellian at `θ_w` and the wall velocity, with the density that returns the incident mass flux; velocities into the wall: the mirrored interior values. `accommodation < 1` mixes in the specular reflection |
| `diffuse_wall(:gas; velocity, accommodation)` | BGK, BGK mixture | the same with the temperature of the gas at the wall point instead of a wall temperature (for a mixture its thermodynamic temperature, `n_dof n k_B T = 2 (E − ρ |U|² / 2)`): can exchange heat with a non-equilibrium gas even at zero net mass flux |

With `diffuse_wall(θ; accommodation = 0)`, the outgoing components are specular and the incident components
keep their mirrored interior values. `slip_wall()` reflects the whole state, so the two conditions can give
different ghost states and mass errors. In a 50-particle tube the mass errors were about `6.2e-4` and `1.5e-4`,
respectively.

In the ghost-state diffuse condition, the incident components come from the mirror point. The incident flux used
to balance emission, and the temperature for a `:gas` wall, come from the interior distribution fitted at the wall
point. In the block wall's reduction pass, only the specular share can need mirror rows. A fully diffuse reduction
uses the wall-point rows and accepts `Y = nothing` for the mirror rows.

On a state split over devices, fully diffuse walls exchange [sums or wall-point rows](@ref "Fully diffuse walls on split BGK states").
After the parts exchange the reduced wall parameters, the apply pass uses each part's own mirrored blocks.
Specular walls and walls with partial accommodation gather all ghost rows of the wall on each part.

**Conservative walls.** `diffuse_wall(θ_w; conservative = true)` makes every pair of an interior particle with a ghost of the wall a wall face of its own (HyperCloudCore's page "Wall Faces"): the ghost's side of the pair is the wall's Maxwellian with the density that returns what the particle sends through *this* pair (HyperCloudCore computes it from the run's numerical flux, the exact upwind flux of every velocity; HyperCloud supplies the Maxwellian, `wall_emission`, the number density of every species, `wall_mass`, and for a mixture the scaling species by species), and the pair defects of the interior pairs next to the wall are handed back through the wall's emission. A closed vessel then keeps its content. With the ghost states alone it does not: a ghost carries one state, the mirror image across its face with an emission balanced along that face's normal, while the flux through a pair has the pair's own direction and weight, and next to a corner a ghost is also the neighbour of particles on the other face's side, where its state means nothing (on the orifice of the mixture model 86 % of the scheme's mass rate went through the 4 % of the ghost pairs whose connecting line crosses another face than the ghost's). Use the option with `:Grid_volumes => :mls`: the content it conserves is that of the cloud's volumes, and the default Shepard volumes are no quadrature at a wall.

With the option the vessel of the orifice keeps its content to about $10^{-4}$ where the ghost states alone lose or gain percents (+4 % of helium without a limiter), the mass error of the hot-wall tube becomes second order instead of first, and the temperature at the hot wall is closer to its limit at every resolution. The block form gives the standard run. The measurements are on HyperCloudCore's [Wall Faces](@extref HyperCloudCore Wall-Faces) page (linked from its "Results" section), the cost on [Benchmarks](@ref).

### Mirror transport with residual hand-back

Use `diffuse_wall(Tw; conservative = :mirror_handback)` on all physical wall tags of a
single-gas BGK vessel when both MLS mass conservation and sliding-wall shear
matter. The ordinary reconstructed mirror state supplies the transport flux. Each
stage measures its residual and returns it through the entering velocity half of
the wall Maxwellian. Periodic seams do not need a wall condition.

The vessel may have open faces: tags with `FixedDirichlet()` or `OutflowBC()`, for example the far faces
of two reservoirs joined by a channel. Their ghost slots stay ordinary boundary fluxes, outside the
hand-back: the total transport mass rate of the MLS mass equals the signed flux through the open ghost
slots to round-off. This is a global balance; an individual wall has no separate
zero-flux guarantee. A closed vessel keeps its mass to round-off as before.
Limits of this first version: `:Boundary_open_flow` (inflow profiles and section metrics) is still
rejected, and the emission factor of each wall-layer particle must stay in $[-1, \text{cap}]$ (cap 4).
Hand-back never clips it: a stage that leaves the interval fails with "emission factor would clip", the
factor and the violated bound. A steep jump next to the walls can violate either bound; at the corner
where an open face meets a hand-back wall a reservoir density of 1 against 0.5 in the gas gave
$\mu \approx -1.3$, below the lower bound, so start such runs with smooth data there.

Use `:Grid_volumes => :mls`, `:Scheme_name => :MUSCL`, `:Scheme_order => 2`,
`:Scheme_streamed => true` and either `:Flux_name => :Rusanov` or `:Flux_name => :AlignedRusanov`.
Both fluxes use displacement ordering at full reconstruction order. AlignedRusanov uses the
directed divergence weight if either endpoint has a reduced reconstruction order. The divergence fit must
have reciprocal support in the interior. On clouds that need it, enable
[`:Scheme_conservative_plain_weights`](@ref "Shared wall density and conservative interior weights").
Standard states and whole block states on one device are supported. Block launches may
process the blocks in chunks while retaining the complete stage.

Every active physical tag is either a hand-back wall or an open face (`FixedDirichlet`,
`OutflowBC`). The walls need a fixed positive temperature and full accommodation. A constant
`velocity` must be tangential to every normal of the tag. Use `velocity_field` for a curved
wall. The runner rejects mixtures (including one-species wrappers), `:gas`, partial
accommodation, mirror-only or pairwise tags, specular walls and other conditions next to
hand-back walls (the message names the tag and what it has), `:Boundary_open_flow`, nonempty
`:Flux_shared_wall_tags`, active MOOD, grid movers, moving or free geometry, and adaptivity.
With a pre-built `:Grid_domain`, set the wall conditions in the domain's own boundary map.
See HyperCloudCore's [Wall Faces](@extref HyperCloudCore Wall-Faces)
for the operator requirements.

On a three-thread KernelAbstractions CPU run of the 152-particle Float64 channel with
576 velocity populations in blocks of 16, median RK2 steps took 19.34 ms with hand-back,
19.49 ms with pairwise closure and 17.40 ms with mirror-only walls. These are Core
fixture timings. Accelerator cost has yet to be measured.

### Prescribed sliding velocity on a named patch

Supply `velocity_field` in place of a constant `velocity` to vary the tangential speed
along a static boundary. For example, an MSH file with physical groups `inner` and
`outer` can describe a fixed annulus whose inner wall rotates counterclockwise about
`(0, 0)` at angular speed `0.04`.

```julia
params[:Grid_domain] = :shape
params[:Grid_surfaces] = Dict("annulus" => SurfaceFile("annulus.msh"))
params[:Grid_shape] = "surface_mesh(\"annulus\")"
params[:Grid_bc] = Dict(
    "annulus/inner" => diffuse_wall(1.0; velocity_field = RigidWallRotation((0.0, 0.0), 0.04),
                                  conservative = :mirror_handback),
    "annulus/outer" => diffuse_wall(1.0; conservative = :mirror_handback),
)
params[:Grid_volumes] = :mls
params[:Scheme_name] = :MUSCL
params[:Scheme_order] = 2
params[:Scheme_streamed] = true
params[:Scheme_conservative_plain_weights] = true
params[:Flux_name] = :Rusanov
```

Torque accuracy with conservative closure is under study. The fitted traction
still needs to be compared with the angular momentum exchanged at the numerical
wall. In the mirror-only free-molecular case, the torque estimated from both walls
agreed with the analytic reference within 0.15 %.

[`RigidWallRotation`](@extref HyperCloudCore HyperCloudCore.RigidWallRotation) also takes
an axis point, an axis direction and an angular speed in 3-D. A custom field must be
a pure, kernel-compilable isbits callable accepting world coordinates as `Space{D,T}`
and returning a finite real `D`-vector. Direct solver construction accepts isbits
closures. For run dictionaries use a data functor with a registered PDEStudioCore
parameter identity. A field and its patch assignment enter the run and checkpoint identity.

The ghost operator and conservative emission sample the same wall point at the ghost
foot. They project the velocity onto the numerical wall's tangent plane. The conservative
flux uses the static grid frame. HyperCloudCore's
[`patch_load`](@extref HyperCloudCore HyperCloudCore.patch_load) samples the field at the
quadrature points for kinetic traction. Apply the boundary conditions before measuring
loads from a state whose ghosts need refreshing.

A field requires a static patch. Leave `:Flux_shared_wall_tags` unset whenever
a field is present. Use a prescribed temperature and full accommodation for conservative
wall faces with a field. For conservative fields, splitting blocks over multiple
`:PDE_devices` requires pairwise closure (`conservative = true`). The hand-back example
uses one device. Ghost-only walls also support `:gas` and partial accommodation. Request
patch loads at snapshot times through [`:patch_loads`](@ref "Configuration Reference").

### Moving walls and free bodies

Pairwise closure also works on the walls of `Moving` pieces and of free bodies, and with `diffuse_wall(:gas; conservative = true)`. A pair with a moving wall is closed in the frame of the wall: what the particle sends relative to the wall (the velocities with `(v − w)·n > 0`, the per-velocity upwind flux of the frame) returns with the wall's Maxwellian at the wall's velocity there (for `:gas` at the temperature of the particle), so the pair carries the flux of the wall's motion and the gas in front of an advancing wall is compressed by exactly what the wall sweeps (HyperCloudCore's page "Wall Faces", "Moving walls").

In 1-D what is left at a moving wall is first order and bounded. In the lid-driven cavity with a free body the gain of the ghost states (3.7 % by $t = 5$) becomes a loss of about 0.15 % per unit time once the body travels, and the body's path changes: with the option it is slower. The numbers are on HyperCloudCore's [Wall Faces](@extref HyperCloudCore Wall-Faces) page and on [Verification](@ref "Walls and moving boundaries: measurements"). Pairwise closure on static walls with a prescribed temperature supports `:PDE_devices`. Moving faces, `:gas` temperatures, and `:Flux_shared_wall_tags` require one part. Conservative diffuse walls require full accommodation.

Ghosts behind the corners and edges of a box are reflected in the face whose tag they carry (HyperCloudCore's ghost geometry), so a uniform flow along slip walls survives the corners with an inflow and an outflow exactly. All of them need a shape-based domain (`:Grid_domain => :rectangular`, `:spherical` or `:shape`); the walls of a box are tagged `2d − 1` / `2d` per axis, so `:Grid_bc => Dict(1 => FixedDirichlet(), 2 => slip_wall())` is a tube with an inflow on the left and a wall on the right. `degree` and `bounded` of the underlying `MirrorBC` are keyword arguments of both constructors.

## Shared wall density and conservative interior weights

`:Flux_shared_wall_tags` selects faces that share one normal emission density per particle, face and species.
Use a fixed 2-D or 3-D box, a static cloud and fully accommodating conservative diffuse walls at a prescribed
wall temperature. On selected faces the velocity must be tangential. With standard face tags, `(3, 4)` selects
the bottom and top of a 2-D Couette channel. Use MUSCL without active first-order moment correction on one device.
Other conservative diffuse faces close their ghost pairs individually.

`:Scheme_conservative_plain_weights => true` projects the cached linear divergence weights so each pair of
plain interior particles exchanges equal and opposite volume-weighted fluxes. Use a static cloud with particle
adaptivity disabled and streamed MUSCL of order 1 or 2. Set `:Scheme_streamed => true` for the standard BGK form.
Use `:Grid_volumes => :mls` to measure mass with the same volumes. A fixed Couette box can use these settings.
The projection alone does not enforce the wall mass balance: that needs walls that close their pairs (pair closure,
hand-back or shared faces). With mirror-only walls it can make the drift or the inflow/outflow imbalance worse (see
"Which wall closure?"), and the run warns.

```julia
params[:Flux_shared_wall_tags] = (3, 4)
params[:Scheme_streamed] = true
params[:Scheme_conservative_plain_weights] = true
```

In the Couette measurements, sharing the density brought the near-lid gas speed from `0.703` to `0.980` times
the lid speed. Adding the projected weights reduced the relative mass drift from `−2.6e−2` to `−1.6e−11` on a
16 × 64 channel. With both options, the drift in a jittered 32 × 32 cavity with MOODk went from `+2.0e−6`
to `−1.4e−13`.

Omit the keys to keep the pairwise wall closure, the original interior weights and the existing configuration
hash. PDEStudioCore includes explicitly supplied parameter entries in the hash, including `()` and `false`.
Using either option requires a HyperCloudCore release that includes both features.

## Known limitation: tangential flow along pair-closed walls

The per-pair closure for `conservative = true` gives the wrong tangential momentum exchange for flow along a wall,
at a wall at rest (about 39 % too much drag in the operator test of "Which wall closure?", the same at a/h = 10, 20
and 40 and linear in the drift speed over the tested range) and it can mispredict the shear at a tangentially sliding wall
(too low in the measured fixed-geometry channel and annuli below). Every 2-D or 3-D run whose MUSCL scheme closes active wall tags in pairs warns
once; the warning names a sliding wall when it detects a tangential component of `velocity` or of `velocity_field`
sampled at the ghost's wall point. The closure uses coordinate-wise
half fluxes along oblique MLS slots and scales the emission to cancel the full slot mass flux,
which has a tangential contribution. This changes the tangential momentum exchange.

The warning is not given for walls whose faces are listed in `:Flux_shared_wall_tags`.

In free-molecular CPU runs with 24 × 24 velocity nodes over ±5, a flat periodic channel with lid
speed 0.04 gave shear errors of −16.7 % with the pair closure, +0.11 % with mirror-only walls and
+0.20 % with the shared planar closure, relative to the discrete reference. Both conservative
closures preserved MLS mass to roundoff. The mirror-only run had an MLS mass change of
`+1.43e-6`. Rotating a wall by 45° roughly doubled the pair closure's shear with quiescent
incidence. In an annulus with radii 1 and 1.5 and inner-wall speed 0.04, the pair closure preserved
MLS mass to roundoff but gave torque about 18 % low and an imbalance between the inner and outer
walls. The mirror-only torque error was −0.15 %.

For a supported single-gas BGK vessel (closed, or with open faces), select
[mirror transport with residual hand-back](@ref "Mirror transport with residual hand-back")
to preserve MLS mass while recovering the sliding-wall shear. On the same periodic
channel, hand-back gave a bulk shear of `0.01609217` versus the discrete reference
`0.01607498`, with an absolute MLS mass change of `3.1e-16` at `t = 3`.
Mirror-only walls are available through `conservative = false`. Supported flat box walls can also use
[`:Flux_shared_wall_tags`](@ref "Shared wall density and conservative interior weights").

## Known limit: moving diffusive walls on jittered clouds

Both options below are off by default, and the defaults are unchanged. A conservative diffuse wall that moves
along its own face (a lid: a wall at rest with a tangential wall velocity) on a **jittered** cloud with the
default pairwise closure drives the adjacent gas to only about 0.70 of the wall speed. On lattices, and with
ghost-state walls, the gas next to the wall reaches about 0.95 to 1.0 of the wall speed. In an 8 × 32 Couette
channel the near-wall gas speed was 0.703 of the wall speed (fitted slope 0.707).

## Optional fixes

**Option 1: `:Flux_shared_wall_tags`** (fixed box faces, MUSCL; see [Shared wall density and conservative interior
weights](@ref)) fixes the wall speed: 0.980 of the wall speed in the same Couette channel (fitted slope 0.707 → 1.046). Alone it makes the
mass drift on jittered clouds worse: a relative drift of magnitude 3.6e-2 in a 16 × 64 Couette channel, and from
−2.4e-2 to −6.1e-2 in a 128² lid-driven cavity at Re 400 on a V100. On a device the dynamic wall-pair kernel goes
from 254 to 255 registers and from 136 B to 216 B of stack (NVPTX probe; not yet profiled on a GPU). The step
time grows by about 3 to 5 %.

**Option 2: `:Scheme_conservative_plain_weights`** (static clouds, streamed MUSCL with a linear divergence fit, the
MUSCL2 family: `:Scheme_order` 1 or 2) brings the mass drift to round-off. Higher-degree fits
(MUSCL3 and up), moving grids and moving wall geometry, and particle adaptivity are refused, and the option needs
`:Scheme_streamed => true`. In the 128² cavity at Re 400 on a V100 the drift went from −6.05e-2 to −9e-10 together with
option 1. With option 2 alone the drift is at round-off and the lid speed is unchanged. Warm setup took 1.2, 2.8,
12.2 and 36.9 ms at 24², 32², 48² and 64² in 2-D. A 32³ cloud in 3-D took 130 s and 2.75 GB (CG), so setup in 3-D
beyond 16³ is slow. Peak device memory was unchanged in the 2-D V100 runs (442 MiB at 128²); it was not measured
in 3-D. The step time grows by about 2 to 5 %.

**Both together** (V100, cavity at Re 100, 128²): the mass drift went from −3.0e-2 to −2.2e-10, the gas next to
the lid moves at 0.98 to 1.0 of the lid speed, and the centreline error against Ghia et al. went from 0.245 to
0.092 U (Re 400, 128²: from 0.352 to 0.273 U). The options do **not** remove the remaining error against Ghia
et al.: that error is numerical viscosity (under investigation), not the walls.

**Guidance.** Do not enable the options by default. Enable option 1 when the speed of a moving diffusive wall
matters, option 2 when round-off mass conservation matters in a closed domain on a static MUSCL2 cloud, and both
for a cavity-type case. Ghost-state walls (`MirrorBC`, `ExtrapolationBC`; see HyperCloudCore's
[Boundary Conditions](@extref HyperCloudCore Boundary-Conditions) for where each applies) are an alternative where mass conservation is not critical: at Re 100 their centreline error was 0.064 U at 128² and 0.0165 U at
256².

## Prescribed wall velocity is not wall motion

`diffuse_wall(θ_w; velocity = …)` and `velocity_field` make a **static wall with a prescribed velocity**: the
wall emits the Maxwellian at that velocity, and nothing else about it changes. The geometry does not move, the
particles are not displaced, no tangential displacement of the wall is modelled, and a sliding behaviour is not implied
by the velocity (decision of the maintainers; an explicit sliding-wall type may come later). A sliding lid, a
Couette plate or a rotating cylinder on fixed geometry is therefore a static wall with a velocity, not a moving piece:

```julia
# lid of a cavity: the wall at the top stays at y = 1 and slides at w = 1 in x
4 => diffuse_wall(300.0; velocity = (1.0, 0.0))
```

A `Moving` piece ([Moving Boundaries](@extref HyperCloudCore Moving-Boundaries)) or a free body is different: its geometry moves (the
ghosts travel with it, the cloud makes way for it, the normal velocity of the wall sweeps the gas), see "Moving walls"
and "Free bodies" below. A constant `velocity` must be tangential to the normals of its tag, so it never sweeps the
gas normal to the wall. Whether the closure keeps the tangential momentum of a gas moving with such a wall depends on
the closure; for the pair closure see "Known limitation: tangential flow along pair-closed walls" above.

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

The canvas must reach beyond a moving face: a face on the end of the canvas shares its ghosts with the static wall there, and the grid refuses it. Keep the step below a quarter spacing per step for the piece (`|w| Δt ≤ Δx / 4`; the CFL number does not see the wall speed). Walls, conservative walls, moving pieces and free bodies at least a tenth as dense as the gas do not lower the CFL limit of a kinetic run; a lighter free body does (see [Time step of kinetic runs](@ref)).

**Caching.** The motion of a `Moving` piece is a function, and the parameter hash reduces functions to `"Closure"`: two runs that differ only in the motion of a shape instance share one cache file, and the second returns the first's result. Give the shape as a string of code instead, which the hash sees in full and in which `T` is the run's float type (so it works in Float32 too); [`euler_1d_piston`](@ref) does this:

```julia
params[:Grid_shape] = "intersect(Tagged(Cuboid((T(0),), (T(1.5),)), 1), Moving(Tagged(HalfSpace((T(1),), (T(1),)), 2), translating((-T(0.5),))))"
```

The runners check the wall operators before the first step: an operator without a method for the equation (`SlipWall` on linear advection, `DiffuseWall` on Euler) or a sliding velocity of the wrong length is an `ArgumentError` naming the boundary tag, not a `MethodError` from inside the kernel.

A prescribed diffuse wall needs a moment fit with a negative energy multiplier on the velocity grid.
When a local diffuse fit fails during a run, the ghost keeps the mirrored state and a conservative face
has no diffuse emission at that point. A specular reflection off the node grid interpolates the whole
distribution if its equilibrium fits fail.

The kernels of a wall get the operator in its kernel form (HyperCloudCore's [`kernel_tables`](@extref HyperCloudCore HyperCloudCore.kernel_tables)), which for a `DiffuseWall` says in its type whether the wall is fully diffuse: the kernels of a wall with `accommodation = 1` contain no specular share at all (no reflection off the velocity grid, no parameters of it), those of a wall with `accommodation < 1` the mixture of both. The `DiffuseWall` itself, its configuration keys and parameter hashes are the same for both.

## Free bodies

`free_body(shape; density, …)` in the place of a `Moving(shape, motion)` makes the piece a free rigid body (HyperCloudCore, [Free bodies](@extref HyperCloudCore Free-bodies)): the time stepper integrates its motion from the force and the torque the gas exerts on it, and the gas sees the moving wall through the conditions as above. HyperCloud supplies the load:

| Equation | moments fitted at the body's surface | traction on the wall |
|:--|:--|:--|
| Euler | the conserved state | the pressure along the normal, `p n` |
| BGK | `ρ`, `ρu`, `Π_ab = ∫ v_a v_b f dv` | the momentum flux in the frame of the wall, `φ n` with `φ = Π − w ⊗ ρu − ρu ⊗ w + ρ w ⊗ w` |
| BGK mixture | the same, summed over the species with their masses | `φ n` with `φ_ab = Σ_s m_s ∫ (v_a − w_a)(v_b − w_b) f_s dv` |

The kinetic traction is the momentum the molecules hand to a wall that neither absorbs nor emits mass, the stress tensor relative to the wall of Tiwari, Klar and Russo; for the Chu-reduced distribution its in-plane part is a moment of `f` alone. Both forms of the BGK models have it (the block form adds the moments of a particle over its blocks in a kernel). HyperCloudCore fits the moments of the body's ghosts at the body's surface and extrapolates them to it ([`body_load`](@extref HyperCloudCore HyperCloudCore.body_load)), every step from the conditions applied afresh to the state. A ghost of a diffuse wall holds the incident half of the distribution taken at its mirror point and the wall's Maxwellian (with the density that returns the incident mass) at its foot point: not the distribution at the wall, but one whose moments differ from it by the ghost's depth times their normal derivative, which the affine fit cancels to first order. (The moments of the gas next to the wall miss the emission: in a drifting gas the load started at zero and caught up with the momentum the gas loses only over many steps, up to HyperCloudCore 0.10.1.) This is the momentum the wall exchanges for the walls whose ghosts hold the condition evaluated for the wall: `diffuse_wall` of every accommodation, also for mixtures, and the slip wall of the Euler equations. It is not for two others:

- the kinetic `slip_wall` (specular reflection) stores the whole reflected distribution in its ghosts, whose moments carry no drag: a slab in a gas drifting at 0.3 has a load of 0 where the specular drag is 0.957 (as with the fit of the gas before);
- a wall with `conservative = true` exchanges the gas's momentum through its wall-pair fluxes (see "Conservative walls" above), which the ghosts' load does not balance: a disc held in a drifting gas takes 0.63 and 0.68 of the momentum the gas loses at 12 and 24 particles across (0.22 and 0.46 with the fit of the gas).

```julia
L = "union(Cuboid((T(0.4), T(0.35)), (T(0.6), T(0.45))), Cuboid((T(0.5), T(0.45)), (T(0.6), T(0.65))))"
params[:Grid_domain] = :shape
params[:Grid_shape]  = "Cuboid((T(0), T(0)), (T(1), T(1))) - free_body(Tagged($L, 5); density = 17.6, clearance = 0.025, " *
                       "contact = PointRepulsion(2e-4, 0.1; range = 0.0875))"
params[:Grid_bc]     = Dict(1 => diffuse_wall(300.0), 2 => diffuse_wall(300.0), 3 => diffuse_wall(300.0),
                            4 => diffuse_wall(300.0; velocity = (1.0, 0.0)),      # the lid
                            5 => diffuse_wall(:gas))                               # the body: at the temperature of the gas
```

With these walls the gas of the closed cavity gains mass (1 % by `t = 2` and 3.7 % by `t = 5` at `Δx = 1/40`), and the load on the body inherits it: build every wall with `conservative = true` and set `:Grid_volumes => :mls` (see "Conservative walls" above).

Give the shape as a string, as for a `Moving` piece: the body's parameters are then part of the parameter hash. The run stores the body's state at every snapshot as statistics ([`HyperCloud.BODY_STATISTICS`](@ref): `:body_x`, `:body_y`, `:body_angle`, `:body_vx`, …, `:body_force`, `:body_torque`, `:body_contact`; in 3-D the angular velocity `:body_wx`, `:body_wy`, `:body_wz` and the torque `:body_tx`, `:body_ty`, `:body_tz` instead of `:body_angle`, `:body_omega`, `:body_torque`; a second body's as `:body2_x`, …) and the trajectory of every time step in the metadata (`sim.metadata[:bodies]`: `:time`, `:center`, `:angle`, `:velocity`, `:angular_velocity`, `:force`, `:torque`, `:contact_force` per step, with the body's `:mass`, `:inertia` and `:center_of_mass`). A checkpoint holds the trajectory, so a resumed run continues it.

The body is advanced once per step with the load of the step's start (the semi-implicit Euler method, as the first-order scheme of Tiwari, Klar and Russo); `clearance` and the contact model `PointRepulsion(C_r, l_r; range)` keep it off the other walls, which the gas of an Eulerian cloud does not. Moving pieces and free bodies also work with split BGK states (`:PDE_devices`) with HyperCloudCore 0.11.2 or later. Each part sweeps the same cloud, and the body loads are summed over the parts.

## Fully diffuse walls on split BGK states

With HyperCloudCore 0.11.2 or later, a fully diffuse ghost wall at a prescribed temperature exchanges one sum
per ghost on a BGK state split over two or more devices with a bits-type precision. Each device contributes
the incident mass flux of its blocks for each species. The wall uses the total flux to set the density of the
emitted Maxwellian. Changing the partition can change the flux sum at round-off scale.

For ghost walls using `:gas` or non-bits precisions, each device gathers the wall-point rows for its share of the
ghosts. This preserves the order of the gas-moment reduction. At low gas temperatures, even a small change
in those moments can change whether the Maxwellian fit is accepted or the mirrored distribution is used.

Split BGK runs support conservative diffuse walls with full accommodation, static faces, prescribed temperatures
and pairwise closure. Moving conservative walls, conservative `:gas` walls and shared-tag closure require a single part.

## Measurements

The shock reflection and the piston of the Euler slip wall, the equilibrium and hot-wall tests of the kinetic walls, the
free slab and the bodies at rest are listed on the [Verification](@ref "Walls and moving boundaries: measurements") page.

## API

```@docs
SlipWall
DiffuseWall
slip_wall
diffuse_wall
HyperCloud.BODY_STATISTICS
HyperCloudCore.stress_moments(::EulerEquation{D, M, T}, ::State{M, T}) where {D, M, T}
HyperCloudCore.stress_moments(::BGKEquation{D, M, T, NV1, NV}, ::State{M, T}) where {D, M, T, NV1, NV}
euler_1d_piston
exact_piston
```
