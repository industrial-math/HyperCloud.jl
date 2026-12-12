# Benchmarks

Run times of HyperCloud's models. The step throughput of the engine on CPUs and GPUs, the block pipeline on NVIDIA GPUs
and the cost of single numerical features are on HyperCloudCore's
[Benchmarks](https://www.industrial-mathematics.org/HyperCloudCore.jl/dev/benchmarks/) page; `benchmark/runners.jl` of this
package compares whole runs on the CPU and the GPU. The accuracy results are on the [Verification](@ref) page. Kinetic runs need far fewer steps than the customary
`:Time_CFL` of 0.2–0.3 gives them: CFL 2.5 in 2-D is stable for every relaxation time and costs 8–13 times fewer steps at
the same cost per step ([Time step of kinetic runs](@ref)).

## Cost of the velocity space: measurements

The [BGK model](@ref "BGK Equation") in its `SVector` form. Measured on 8 threads (ARS222, MUSCL3 with the Venkatakrishnan limiter, regular lattice, `Float64`),
one time step and the first (compiling) step:

| D | M | particles | step / particle | first step | per-particle buffers | neighbour-slot buffers |
|:--|--:|--:|--:|--:|--:|--:|
| 1 | 16 | 4000 | 0.32 µs | 3 s | 1.9 KiB | 10 × 0.27 KiB |
| 1 | 64 | 4000 | 1.6 µs | 5 s | 6.8 KiB | 10 × 1.0 KiB |
| 1 | 128 | 4000 | 3.2 µs | 11 s | 13 KiB | 10 × 2.0 KiB |
| 1 | 256 | 4000 | 7.1 µs | 30 s | 26 KiB | 10 × 4.0 KiB |
| 2 | 16 | 64² | 2.4 µs | 5 s | 3.1 KiB | 36 × 0.41 KiB |
| 2 | 64 | 64² | 5.8 µs | 15 s | 9.1 KiB | 36 × 1.5 KiB |
| 2 | 144 | 64² | 16 µs | 40 s | 19 KiB | 36 × 3.4 KiB |
| 2 | 256 | 64² | 30 µs | 95 s | 33 KiB | 36 × 6.0 KiB |

The cost per particle grows linearly with ``M`` up to a few hundred equations. In 2-D the per-slot
buffers of the scheme (the flux differences of every neighbour, ``(D + 1) M`` values per slot)
dominate the memory, about 6× the per-particle buffers, and the compile time of the first step grows
faster than ``M``; ``16 \times 16`` velocities still work (95 s to compile, 30 µs per particle and
step). About a third of a step is the collision (two equilibria per stage), a third the gradient
pre-pass with the limiter, and the rest the flux pass.

## Walls and free bodies

- The limiter run of the He–Ar orifice with conservative walls (``\Delta x = 1/55``) takes 35 % longer than with the ghost
  states, where a quarter of the particles lie next to a wall; the lid-driven cavity with the free body a third longer.
- The L-shaped body of Tiwari, Klar and Russo in the He–Ar lid-driven cavity (40² particles, 12² velocities, block width
  8): 0.8 s per step on 6 CPU threads.
