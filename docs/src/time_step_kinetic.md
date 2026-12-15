# Time step of kinetic runs

The BGK models ([BGK](@ref "BGK Equation"), the gas mixture) run with `:Time_CFL` far above 1: the CFL number of
HyperCloudCore is conservative for them by a factor of 3 to 11 (the measured limits below), and a run at the customary
0.2–0.3 takes 8–13 times more steps than one at the recommended 2.5 (2-D), with errors that differ by a few per cent. This page says what the number means for a kinetic run, where the runs become unstable, what
a larger step costs in accuracy, and which number to use. The meaning of `:Time_CFL` is the same as for every other
equation; only the recommended values differ.

## The bound

`:Time_CFL => c` sets the step `Δt = c Δt₁` with HyperCloudCore's [CFL time step](@extref HyperCloudCore CFL-time-step),

```math
\Delta t_1 = \min_i \frac{1}{D \sum_j \sum_d \lvert c^{(d)}_{ij} \rvert \max\big(\lambda_d(U_i), \lambda_d(U_j)\big)} ,
```

with the first-derivative weights ``c_{ij}`` of the divergence fit at particle ``i``. For the discrete-velocity models
`max_eigenvalue` is the largest node speed of the velocity grid along the axis, ``\lambda_d = v_{max,d}`` (the
largest over the species of a mixture), the same for every particle, block and component. Thus

```math
\Delta t_1 = \frac{1}{D\, \max_i \sum_d v_{max,d} S_{i,d}}, \qquad S_{i,d} = \sum_j \lvert c^{(d)}_{ij} \rvert ,
```

a property of the cloud and the velocity grid alone, recomputed every step. The speed factors out of the
sum over axes when ``v_{max,d}`` is common to all axes. The standard and the block form use the same bound.
On a periodic unit square with exponential weights (``\alpha = 1``, ``R = 2.5\,\Delta x``), the
Taylor-fit time step was 0.40 % and 0.83 % larger than the step from cached slot weights on
``24^2`` and ``48^2`` particle clouds, respectively. Both measurements used jitter ``0.2\,\Delta x``
with seed 42, streamed MUSCL2 with hard Venkatakrishnan limiting, a uniform ``16^2`` velocity grid
on ``[-4, 4]^2``, and block width 8. The difference varies with cloud size and weight radius. With
the same settings, a ``32^2`` cloud gave +0.24 %. Increasing the radius to ``R = 3.5\,\Delta x``
on the ``24^2`` cloud gave −0.31 %.

**What CFL 1 is.** On a lattice with the central 3-point weights (``S_d \Delta x = 1``), CFL ``D`` is the classical
first-order upwind condition of the corner node, ``\sum_d \lvert v_d\rvert \Delta t / \Delta x \le 1``. The MLS
stencils average over the support radius and have smaller norms, ``S_d \Delta x`` = 0.68–0.79 at ``R = 2.5\,\Delta x``
and 0.51–0.56 at ``R = 3.5\,\Delta x``: CFL 1 is a per-axis Courant number ``v_{max} \Delta t / \Delta x`` of the
fastest node of 0.34–0.49 in 2-D and 0.14–0.20 in 3-D (1-D, ``R = 5.5\,\Delta x``: 3.3).

**Why the runs are stable far above 1.** Four factors, each measured:

| Factor | Size | Origin |
|:--|:--|:--|
| ``1/D`` in the formula | ``D`` | the positivity argument of the first-order scheme holds up to CFL ``D``; the ``1/D`` keeps CFL 1 inside it in every dimension |
| every axis at its largest speed at once | 1.3–1.4 (2-D), 1.6 (3-D) | the corner node sees ``\lvert c_x v_x + c_y v_y \rvert``, which is smaller on diagonal neighbours: the exact positivity limit of first-order upwind, per node and particle, is CFL 2.5–2.7 in 2-D and 4.8–4.9 in 3-D |
| linear stability beyond positivity | 1.2–1.3 | the two-stage explicit part of ARS222 is stable beyond the positivity limit: CFL 3.4 in 2-D without collisions (RK3: 4.2) |
| a stiff collision | 1–3.5 | when ``\Delta t \gg \tau``, a stiffly accurate implicit collision projects every stage onto the local Maxwellian; the fast nodes, which set ``\Delta t_1``, no longer carry modes of their own, and what remains moves at ``\lvert u \rvert + c_s`` instead of ``v_{max}`` |

The last factor depends on ``\Delta t/\tau``, not on the cloud: it shrinks when the cloud is refined or the gas is
rarefied, and it is absent without collisions. The limit that holds for every ``\tau`` is the collisionless one.

## Measured stability limits

The largest CFL number at which a run stayed stable (bisection to 5 %; stable: up to 2000 steps or 20 transport times
``L / v_{max}`` without growth, at least 200 steps; growth means that the largest ``\lvert f\rvert`` at a velocity node
exceeded 10 times its envelope over a run at CFL 0.3, or the density or the temperature of a particle became
non-positive; every distribution was perturbed by a deterministic 3 % per particle first). Base: ARS222, MUSCL2 with
the Venkatakrishnan limiter (`:hard`), Float64, block width 8; 2-D on ``24^2`` particles with ``16^2`` velocities,
3-D on ``8^3`` with ``8^3``, 1-D the Sod tube of [`bgk_1d_sod`](@ref) on 165 particles. The wave is periodic
(``\tau = 10^{-3}``, jitter 0.2, ``R = 2.5\,\Delta x``), the cavity has diffuse walls and a lid at 0.3
(``\tau = 10^{-2}``, jitter 0.1, ``R = 3.5\,\Delta x``).

| Case | Variation | Last stable | First unstable |
|:--|:--|--:|--:|
| 2-D wave | base (``\tau = 10^{-3}``) | 10.8 | 11.3 |
| | ``\tau = 10^{-4}`` / ``10^{-2}`` / ``10^{-1}`` / ``1`` / ``\infty`` | 10.8 / 3.8 / 3.5 / 3.4 / 3.4 | 11.3 / 4.0 / 3.7 / 3.5 / 3.5 |
| | ``48^2`` particles: ``\tau = 10^{-3}`` / ``10^{-2}`` / ``\infty`` | 8.0 / 3.7 / 3.4 | 8.4 / 3.8 / 3.5 |
| | lattice (``\tau = 10^{-3}`` / ``\infty``); ``R = 3.5\,\Delta x`` | 9.9 / 3.2; 10.8 | 10.4 / 3.4; 11.3 |
| | no limiter; MOOD U2/EPD2; MOOD K/EPD2 | 10.8; 10.8; 10.8 | 11.3; 11.3; 11.3 |
| | IMEX Euler; SSP2(3,3,2); ARS233 | 10.4; 24.7; 4.0 | 10.8; 25.8; 4.2 |
| | ``\tau = \infty``: order 1; RK3 | 3.4; 4.2 | 3.5; 4.4 |
| 2-D cavity | base (``\tau = 10^{-2}``); conservative walls | 3.8; 3.8 | 4.0; 4.0 |
| | ``\tau = 10^{-4}`` / ``1`` / ``\infty`` | 8.7 / 3.4 / 3.4 | 9.1 / 3.5 / 3.5 |
| | lattice; ``R = 2.5\,\Delta x``; order 1; no limiter; MOOD U2/EPD2 (also with conservative walls) | 3.8 each | 4.0 each |
| | IMEX Euler; SSP2(3,3,2); ARS233 | 8.4; 11.3; 5.7 | 8.7; 11.8; 5.9 |
| | free L body of density 10 / 1 / 0.1 / 0.01 | 4.2 / 4.2 / 4.2 / 2.7 | 4.4 / 4.4 / 4.4 / 2.8 |
| | a square rotating at ``\omega = 1.5`` (prescribed moving diffuse wall) | 4.0 | 4.2 |
| 2-D He–Ar orifice | mixture, ``30 \times 20`` particles, ``12^2`` velocities per species; MOOD U2/EPD2 | 3.5; 3.5 | 3.7; 3.7 |
| 3-D cavity | ``\tau = 10^{-2}`` / ``\infty`` | 8.4 / 5.7 | 8.7 / 5.9 |
| 1-D Sod | ``\tau = 10^{-5}`` / ``10^{-3}`` / ``\infty``; MOOD U2/EPD1 (``\tau = 10^{-5}``) | 3.7 / 2.5 / 1.5; 3.7 | 3.8 / 2.6 / 1.5; 3.8 |
| | explicit RK2, ``\tau = 10^{-2}`` (collision explicit) | 1.2 | 1.2 |

Float32 runs of the wave and the cavity have the limits of Float64 (10.8 and 3.8).

What the table says:

- **Without collisions every 2-D case stops at the same CFL number**, 3.2–3.4: periodic or with walls, jittered or a
  lattice, ``R = 2.5`` or ``3.5\,\Delta x``, ``24^2`` or ``48^2``. The CFL normalisation absorbs the stencil.
- **Walls, conservative walls, MOOD (U2, K) and the mixture do not lower the limit.** The order 1 scheme does not
  raise it.
- **The stiff collision raises it** to 8–11 (``\Delta t/\tau \approx 10``–40 at the limit) with the stiffly accurate
  tableaus ARS222, IMEX Euler and SSP2(3,3,2); ARS233 gains less (4.0 on the wave). With ``\tau = 10^{-2}`` on
  ``24^2`` particles (``\Delta t / \tau \approx 2``) the limit is 3.7–3.8, and it falls to the collisionless value when
  the cloud is refined.
- **A light free body lowers it.** Bodies of density 10, 1 and 0.1 (the gas has density 1) are as stable as the cavity
  without them (4.2); a body of density 0.01 loses stability at 2.8, through the explicit update of its motion (its
  velocity grows before the gas does).

## The price: time error against the CFL number

The time error is the difference from a run at CFL 0.1 (0.05 in 1-D) on the same cloud, the space error that of
the CFL-0.1 run from a run on a cloud twice as fine (``128^2`` for the 2-D wave, ``64^2`` for the cavity, ``24^3`` for the
3-D wave) or from the exact Euler solution (Sod, ``\tau = 10^{-5}``). L1 norms of the density, lattice clouds, ARS222
MUSCL2 VK, ``12^2`` velocities in 2-D, ``8^3`` in 3-D.

| Case | space error | time error at CFL 0.3 / 1 / 2 / 4 | total error at CFL 0.3 → 4 |
|:--|--:|:--|:--|
| 2-D wave, ``\tau = 10^{-3}``, ``32^2``, ``t = 0.2`` | 3.6e-3 | 9.6e-7 / 1.2e-5 / 4.7e-5 / 1.9e-4 | 3.56e-3 → 3.74e-3 (+5 %) |
| 2-D wave, ``64^2`` | 8.7e-4 | 3.4e-7 / 4.1e-6 / 1.6e-5 / 6.4e-5 | 8.67e-4 → 9.12e-4 (+5 %) |
| 2-D cavity, ``\tau = 10^{-2}``, ``32^2``, transient ``t = 1`` | 4.6e-3 | 1.1e-7 / 1.3e-6 / 5.3e-6 / 2.1e-5 | unchanged (4.60e-3 → 4.58e-3) |
| 2-D cavity, conservative walls | 4.9e-3 | 8.3e-8 / 1.0e-6 / 4.1e-6 / 1.6e-5 | unchanged |
| 2-D cavity, ``24^2``, near steady state ``t = 15`` (against CFL 0.3) | | – / 5.0e-8 / 2.2e-7 / (CFL 3: 4.5e-7) | CFL 4 diverged before ``t = 15`` |
| 3-D wave, ``16^3``, ``t = 0.1`` | 1.2e-2 | 5.5e-7 / 6.5e-6 / 2.6e-5 / 1.0e-4 | 1.187e-2 → 1.196e-2 (+0.8 %) |
| 1-D Sod, ``\tau = 10^{-5}``, ``t = 0.2`` | 9.1e-3 (exact) | 7.2e-6 / 7.9e-5 / 3.3e-4 / diverged | at CFL 1 +0.3 %, at CFL 3 +3 % |

- The time error grows as the square of the CFL number (second order), and it is the same fraction of the space error
  on ``32^2`` and ``64^2`` clouds: both fall as ``\Delta x^2``. On the smooth wave the two meet at CFL 15–18, beyond the
  stability limit; in the cavity and in 3-D the time error stays below 1 % of the space error up to the limit.
- Mass, momentum and energy of the periodic wave are conserved to round-off (``10^{-13}``) at every CFL number; with
  conservative walls the mass of the closed cavity is exact at every CFL number, and with ordinary diffuse walls it gains
  the same 0.11 % by ``t = 1`` at every CFL number (the gain is a property of the walls, not of the step).
- The cost of a step does not depend on the CFL number: 4.2 ms per step at CFL 0.3 and 3, 8.4–8.9 ms with MOOD U2/EPD2
  (2-D wave, ``32^2``, 8 threads): MOOD re-forms no more often, and the implicit collision is a closed-form update
  whose Newton solve (the Maxwellian of the moments) does not see ``\Delta t/\tau``. A step at CFL 2.5 does the work of
  8 steps at 0.3.

- **A free body** (the L body in the ``24^2`` cavity, ``t = 1``, against CFL 0.3): its velocity differs by 0.08 / 0.3 /
  0.7 / 1.0 % at CFL 0.5 / 1 / 2 / 3 (density 10) and by at most 0.08 % (density 0.1); its load by at most 0.05 %
  (density 10). The body's update is first order in time, so this error grows linearly with the CFL number.

## Recommendation

| Situation | Recommended `:Time_CFL` | Lowest measured limit |
|:--|--:|--:|
| 2-D, any relaxation time: periodic, diffuse or conservative walls, MOOD, mixtures | **2.5** | 3.2 (lattice, collisionless) |
| 2-D, stiff collision (``\Delta t \ge 10\,\tau``) with ARS222, IMEX Euler or SSP2(3,3,2) | 6 | 8.0 |
| 2-D, moving pieces | 2.5, and ``\lvert w\rvert \Delta t \le \Delta x/4`` | 4.0 |
| 2-D, free bodies at least a tenth as dense as the gas | 2.5 | 4.2 |
| 2-D, lighter free bodies | 2 | 2.7 (density 0.01) |
| 3-D | **4** | 5.7 (collisionless) |
| 1-D | **1** | 1.5 (collisionless) |
| Float32 | as Float64 | as Float64 (wave 10.8, cavity 3.8) |

The margin is a quarter of the lowest limit of the class, for three reasons: the stability test runs 20 transport
times and a longer run can fail closer to the limit (the cavity at CFL 4, 4 % above its 20-transport-time limit, diverged
before ``t = 15``); the limits were measured on small clouds, and refining a cloud with collisions moves the limit down
towards the collisionless one; and the limit of a configuration not measured here (another weight function, a higher
order, a strongly stretched cloud) may be lower. At the recommended numbers the time error is at most 3 % of the space
error (the smooth wave; well below 1 % in the cavity, in 3-D and in the Sod tube), and the total error grows by at most 2 %.

**A single number:** 2.5 in 2-D (4 in 3-D, 1 in 1-D), 8–13 times fewer steps than 0.2–0.3, whatever the relaxation
time.

A run gets one warning at startup if its CFL number exceeds the warning threshold, chosen conservatively from the
measurements. The thresholds are 1.4 / 3.2 / 5.5 in
1-D / 2-D / 3-D for any relaxation time, 3.5 / 7 / 7 with a constant ``\tau``, ``\Delta t \ge 10\,\tau`` and a stiffly
accurate tableau (ARS222, IMEX Euler, SSP2(3,3,2)). Nothing is changed or refused, and a light free body is not
checked. Moving pieces need ``\lvert w \rvert \Delta t \le \Delta x / 4`` as well ([Moving walls](@ref "Moving walls")):
the CFL number does not see the wall speed, and at CFL 3 on ``\Delta x = 1/24`` a wall faster than about 0.5 violates
it. A free body whose drag time ``M/k`` is shorter than half a step diverges whatever the gas does (the explicit update
of the body, see [Free bodies](@ref "Free bodies")); for a body much lighter than the gas it displaces, check the
step against it.
