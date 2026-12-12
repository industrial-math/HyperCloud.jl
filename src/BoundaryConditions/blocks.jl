# =========================================================================
# Kinetic walls in the block pipeline: the two passes of HyperCloudCore's block `MirrorBC`
# =========================================================================
# The mirrored interior state of every block is in the scratch array `Y` (block b of ghost g at Y[(b - 1) N + g]); the
# reduction over the blocks gives what a wall needs of the whole distribution (the zero-flux density of a diffuse wall,
# the specular parameters), the application gives one block's ghost state. The specular reflection is the exact node
# flip where it applies (an axis-aligned wall whose normal velocity is the grid centre: the mirrored value of the flipped
# velocity, read from its block) and otherwise the reflection off the node grid of `_specular` (the equilibrium of the
# reflected moments plus the interpolated non-equilibrium part, flux-scaled on the emitted velocities).

# --- the specular reflection ------------------------------------------------------------------------------------------
# The parameters of one species at a ghost: the exact node flip (an axis-aligned wall whose normal velocity is the grid
# centre), or the reflection off the node grid of `_specular`: the discrete equilibrium of the reflected moments (α_r)
# plus the non-equilibrium part of the mirrored distribution (f − M[α_f]) interpolated at the reflected velocity,
# scaled by `scale` on the emitted velocities so that the mass flux through the wall vanishes
struct SpecularParams{P, T}
    ax::Int
    flip::Bool
    use_eq::Bool
    alpha_f::SVector{P, T}
    alpha_r::SVector{P, T}
    scale::T
end

# A partial diffuse wall selects a block's component with static indices (the probe's specular apply went from
# 1024 / 2048 B to 0 B per work item for one / two species).
struct _WallBlockSelect{A}
    blocks::A
end
@inline function _block_component(Y::_WallBlockSelect, N::Int, g::Int, boff::Int, ::Val{W}, k::Int) where {W}
    b, j = divrem(k - 1, W)
    return _entry(@inbounds(Y.blocks[(boff + b) * N + g]), j + 1)
end
# Direct component reads on Array storage take less CPU time on both reflection paths.
@inline _block_component(Y::_WallBlockSelect{<:Array}, N::Int, g::Int, boff::Int, ::Val{W}, k::Int) where {W} =
    _block_component(Y.blocks, N, g, boff, Val(W), k)

# The mirrored value of the component with the velocity of `k` flipped along `ax`, read from its block (`boff`: the blocks
# before this species, 0 for a single gas)
@inline function _flipped_value(eq::BGKEquation, Y, N::Int, g::Int, k::Int, ax::Int, boff::Int, ::Val{W}) where {W}
    return _block_component(Y, N, g, boff, Val(W), _flipped_index(eq, k, ax))
end

# The non-equilibrium part of the mirrored distribution (`f` for `off = 0`, `h` for `off = NV`) at the velocity `v`,
# interpolated multilinearly on the node grid, read from the blocks (as `_interp_f` on the single state)
@inline function _interp_neq_block(eq::BGKEquation{D, M, T, NV1, NV}, Y, N::Int, g::Int, boff::Int, use_eq::Bool, α::SVector{P, T},
                                   v::Space{D, T}, off::Int, ::Val{W}) where {D, M, T, NV1, NV, P, W}
    br  = ntuple(@inline(d -> _bracket(_grid_axis(eq), v[d] - eq.center[d])), Val(D))
    acc = zero(T)
    @inbounds for corner in 0:(2^D - 1)
        k, wt = 1, one(T)
        for d in 1:D
            hi = (corner >> (d - 1)) & 1 == 1
            i, t = br[d]
            k  += (hi ? i : i - 1) * _axis_stride(eq, d)
            wt *= hi ? t : one(T) - t
        end
        kk = off + k
        fk = _block_component(Y, N, g, boff, Val(W), kk)
        acc += wt * (use_eq ? fk - equilibrium_component(eq, α, kk) : fk)
    end
    return acc
end

# The reflected value of component `k` before the flux scaling (clipped at zero, as on the single state)
@inline function _specular_raw(eq::BGKEquation{D, M, T, NV1, NV}, Y, N::Int, g::Int, boff::Int, prm::SpecularParams, k::Int,
                               w::Space{D, T}, n::Space{D, T}, ::Val{W}) where {D, M, T, NV1, NV, W}
    kk = k > NV ? k - NV : k
    v, _ = velocity_node(eq, kk)
    c = sum((v - w) .* n)
    base = prm.use_eq ? equilibrium_component(eq, prm.alpha_r, k) : zero(T)
    return max(zero(T), base + _interp_neq_block(eq, Y, N, g, boff, prm.use_eq, prm.alpha_f, v - (2c) * n, k > NV ? NV : 0, Val(W)))
end

# The moments of the mirrored distribution with its mean velocity reflected in the wall frame.
@inline function _reflected_moments(U::SVector{P, T}, w::Space{D, T}, n::Space{D, T}) where {P, D, T}
    ρ  = U[1]
    u  = Space{D, T}(ntuple(@inline(d -> U[1 + d]), Val(D))) / ρ
    ur = u - (2 * sum((u - w) .* n)) * n
    return SVector{D + 2, T}(ρ, (ρ * ur)..., U[D + 2] + T(0.5) * ρ * (sum(abs2, ur) - sum(abs2, u)))
end

# Mass flux through the wall: the incident part of the mirrored state, the emitted part of the reflection.
@inline function _scale_specular(eq::BGKEquation{D, M, T}, Y, N::Int, g::Int, boff::Int, prm::SpecularParams,
                                 w::Space{D, T}, n::Space{D, T}, ::Val{W}) where {D, M, T, W}
    s = _returning(_flux_balance(@inline(k -> _block_component(Y, N, g, boff, Val(W), k)),
                                 @inline(k -> _specular_raw(eq, Y, N, g, boff, prm, k, w, n, Val(W))), eq, w, n), one(T))
    return SpecularParams(prm.ax, prm.flip, prm.use_eq, prm.alpha_f, prm.alpha_r, s)
end

# The specular parameters of a species from the moments `U` of its mirrored distribution
@inline function _specular_params(eq::BGKEquation{D, M, T}, U::SVector{P, T}, Y, N::Int, g::Int, boff::Int,
                                 w::Space{D, T}, n::Space{D, T}, ::Val{W}) where {D, M, T, P, W}
    ax, flip = _node_flip(eq, n, w)
    flip && return SpecularParams{P, T}(ax, true, false, zero(SVector{P, T}), zero(SVector{P, T}), one(T))
    Ur = _reflected_moments(U, w, n)
    α_f, ok1 = _wall_fit(eq, U)
    α_r, ok2 = _wall_fit(eq, Ur)
    prm = SpecularParams{P, T}(ax, false, ok1 && ok2, α_f, α_r, one(T))
    return _scale_specular(eq, Y, N, g, boff, prm, w, n, Val(W))
end

# The specular ghost value of component `k` of a species
@inline function _specular_component(eq::BGKEquation{D, M, T, NV1, NV}, Y, N::Int, g::Int, boff::Int, prm::SpecularParams, k::Int,
                                     w::Space{D, T}, n::Space{D, T}, ::Val{W}) where {D, M, T, NV1, NV, W}
    prm.flip && return _flipped_value(eq, Y, N, g, k, prm.ax, boff, Val(W))
    kk = k > NV ? k - NV : k
    v, _ = velocity_node(eq, kk)
    raw = _specular_raw(eq, Y, N, g, boff, prm, k, w, n, Val(W))
    return sum((v - w) .* n) < zero(T) ? prm.scale * raw : raw
end

HyperCloudCore.wall_reduction_type(::SlipWall, ::BGKBlocks{D, W, T}) where {D, W, T} = SpecularParams{D + 2, T}
@inline function HyperCloudCore.block_wall_reduce(::SlipWall, bk::BGKBlocks{D, W, T}, Y, N, nb, g, wall) where {D, W, T}
    return _specular_params(bk.eq, block_moments(bk, Y, N, nb, g), Y, N, g, 0, wall.velocity, wall.normal, Val(W))
end
@inline function HyperCloudCore.block_wall_apply(::SlipWall, bk::BGKBlocks{D, W, T}, U::State{W, T}, b::Int, prm::SpecularParams, wall, Y, N, nb, g) where {D, W, T}
    off = (b - 1) * W
    return State{W, T}(ntuple(@inline(j -> _specular_component(bk.eq, Y, N, g, 0, prm, off + j, wall.velocity, wall.normal, Val(W))), Val(W)))
end

# The mixture: the parameters of every species
struct MixtureSpecularParams{L, P, T}
    species::SVector{L, SpecularParams{P, T}}
end
HyperCloudCore.wall_reduction_type(::SlipWall, ::MixtureBlocks{D, W, T, NB, L}) where {D, W, T, NB, L} = MixtureSpecularParams{L, D + 2, T}
@inline function _mixture_specular_params(mb::MixtureBlocks{D, W, T, NB, L}, Y, N::Int, nb::Int, g::Int, w::Space{D, T}, n::Space{D, T}) where {D, W, T, NB, L}
    moms = species_block_moments(mb, Y, N, nb, g)
    res = ntuple(Val(L)) do s
        @inline
        boff = @inbounds mb.block_offsets[s]
        _select(@inline(sp -> _specular_params(sp, moms[s], Y, N, g, boff, w, n, Val(W))), mb.mix.species, s)
    end
    return MixtureSpecularParams{L, D + 2, T}(SVector{L, SpecularParams{D + 2, T}}(res))
end
@inline HyperCloudCore.block_wall_reduce(::SlipWall, mb::MixtureBlocks, Y, N, nb, g, wall) =
    _mixture_specular_params(mb, Y, N, nb, g, wall.velocity, wall.normal)
@inline function HyperCloudCore.block_wall_apply(::SlipWall, mb::MixtureBlocks{D, W, T}, U::State{W, T}, b::Int, prm::MixtureSpecularParams, wall, Y, N, nb, g) where {D, W, T}
    s, bl, boff = _species_block(mb, b)
    off  = (bl - 1) * W
    ps   = @inbounds prm.species[s]
    return _select(@inline(sp -> State{W, T}(ntuple(@inline(j -> _specular_component(sp, Y, N, g, boff, ps, off + j, wall.velocity, wall.normal, Val(W))), Val(W)))), mb.mix.species, s)
end

# --- the diffuse (Maxwell) wall ---------------------------------------------------------------------------------------
# The parameters of a ghost: the exponential parameters of the unit-density wall Maxwellian of every species, the density
# that returns the incident flux, whether the wall Maxwellian of the species exists, and the parameters of the specular
# share (`nothing` for the kernel form of a fully diffuse wall, which has none)
struct DiffuseBlockParams{L, P, T, S <: Union{Nothing, SVector{L, SpecularParams{P, T}}}}
    alpha::SVector{L, SVector{P, T}}
    rho_w::SVector{L, T}
    ok::SVector{L, Bool}
    spec::S                                      # the specular share of an accommodation below one
end
# The parameter type of a wall (`wall_reduction_type`) and the specular parameters of a species in it
_diffuse_params_type(::_FullDiffuse, L, P, T) = DiffuseBlockParams{L, P, T, Nothing}
_diffuse_params_type(::Union{DiffuseWall, _PartialDiffuse}, L, P, T) = DiffuseBlockParams{L, P, T, SVector{L, SpecularParams{P, T}}}
@inline _species_spec(::DiffuseBlockParams{L, P, T, Nothing}, s::Int) where {L, P, T} = nothing
@inline _species_spec(prm::DiffuseBlockParams, s::Int) = @inbounds prm.spec[s]
@inline _spec_field(specs::NTuple{L, SpecularParams{P, T}}) where {L, P, T} = SVector{L, SpecularParams{P, T}}(specs)
@inline _spec_field(::NTuple{L, Nothing}) where {L} = nothing

# The flux balance of species `eq` (its blocks start at `boff`): the incident flux of the mirrored distribution and the
# emitted flux of the unit-density wall Maxwellian with the parameters α; the returning density is their ratio
@inline function _block_wall_density(eq::BGKEquation{D, M, T, NV1, NV}, α::SVector{P, T}, Y, N::Int, g::Int, boff::Int, w::Space{D, T},
                                     n::Space{D, T}, ::Val{W}) where {D, M, T, NV1, NV, P, W}
    # (the constants of `equilibrium_component`, once instead of a `log` per node: the same values)
    θh = -one(T) / α[P]
    ch = T(0.5) * eq.K
    lognorm = ch * log(T(2π) * θh)
    return _returning(_flux_balance(@inline(k -> _block_component(Y, N, g, boff, Val(W), k)),
                                    @inline(k -> _equilibrium_value(eq, α, k, θh, ch, lognorm)), eq, w, n), zero(T))
end

# One block of the ghost state of species `eq`: incident components keep the mirrored value, the others take the wall
# Maxwellian (and the specular share for an accommodation below one)
# (`spec = nothing`: the kernel form of a fully diffuse wall, the diffuse value without a specular branch)
@inline function _diffuse_block(eq::BGKEquation{D, M, T, NV1, NV}, U::State{W, T}, off::Int, α::SVector{P, T}, ρw::T, acc::T,
                                spec::Union{Nothing, SpecularParams}, Y, N::Int, g::Int, boff::Int, w::Space{D, T}, n::Space{D, T}) where {D, M, T, NV1, NV, W, P}
    return State{W, T}(ntuple(Val(W)) do j
        @inline
        k  = off + j
        kk = k > NV ? k - NV : k
        v, _ = velocity_node(eq, kk)
        c = sum((v - w) .* n)
        @inbounds if c > zero(T)
            U[j]
        else
            diffuse = ρw * equilibrium_component(eq, α, k)
            spec === nothing ? diffuse :
            acc < one(T) ? acc * diffuse + (one(T) - acc) * _specular_component(eq, Y, N, g, boff, spec, k, w, n, Val(W)) : diffuse
        end
    end)
end

# The specular share of a diffuse wall with an accommodation below one (nothing to reflect otherwise)
# (`moms()` gives the moments of the incident state, evaluated only for an accommodation below one: a full pass over the
# ghost's blocks that a fully diffuse wall does not need; the kernel form of a fully diffuse wall has no specular share)
@inline _diffuse_specular(::_FullDiffuse, eq::BGKEquation, moms, Y, N::Int, g::Int, boff::Int, w::Space, n::Space, ::Val) = nothing
@inline function _diffuse_specular(wd::DiffuseWall, eq::BGKEquation{D, M, T}, moms::F, Y, N::Int, g::Int, boff::Int,
                                   w::Space{D, T}, n::Space{D, T}, ::Val{W}) where {D, M, T, F, W}
    P = D + 2
    T(wd.accommodation) < one(T) || return SpecularParams{P, T}(0, false, false, zero(SVector{P, T}), zero(SVector{P, T}), one(T))
    return _specular_params(eq, moms(), Y, N, g, boff, w, n, Val(W))
end

# The partial wall fits up to three Maxwellians. Use one Newton call site per species so its input, grid view and
# output buffers are reused for the wall, incident and reflected fits (144 B per species in the sm_70 probe).
@inline function _partial_wall_fits(eq::BGKEquation{D, M, T}, w::Space{D, T}, θw::T, U::SVector{P, T},
                                    n::Space{D, T}, interpolate::Bool) where {D, M, T, P}
    αw = α_f = α_r = zero(SVector{P, T})
    ok_w = ok_f = ok_r = false
    for fit in (θw > zero(T) ? 1 : 2):(interpolate ? 3 : 1)
        target = fit == 1 ? _wall_state(eq, w, θw) : fit == 2 ? U : _reflected_moments(U, w, n)
        α, ok = _wall_fit(eq, target)
        if fit == 1
            αw, ok_w = α, ok
        elseif fit == 2
            α_f, ok_f = α, ok
        else
            α_r, ok_r = α, ok
        end
    end
    return αw, ok_w, α_f, α_r, ok_f && ok_r
end

# Diffuse and specular parameters for one species of the wall.
@inline function _diffuse_block_parameters(wd::_AnyDiffuse, eq::BGKEquation{D, M, T}, θw::T, moms::F,
                                            Y, Yw, N::Int, g::Int, boff::Int, w::Space{D, T}, n::Space{D, T}, ::Val{W}) where {D, M, T, F, W}
    α, ok = _wall_parameters(eq, w, θw)
    ρw = ok ? _block_wall_density(eq, α, Yw, N, g, boff, w, n, Val(W)) : zero(T)
    spec = _diffuse_specular(wd, eq, moms, Y, N, g, boff, w, n, Val(W))
    return α, ρw, ok, spec
end
@inline function _diffuse_block_parameters(wd::_PartialDiffuse, eq::BGKEquation{D, M, T}, θw::T, moms::F,
                                            Y, Yw, N::Int, g::Int, boff::Int, w::Space{D, T}, n::Space{D, T}, ::Val{W}) where {D, M, T, F, W}
    reflect = T(wd.accommodation) < one(T)
    ax, flip = reflect ? _node_flip(eq, n, w) : (0, false)
    interpolate = reflect && !flip
    U = interpolate ? moms() : zero(SVector{D + 2, T})
    α, ok, α_f, α_r, use_eq = _partial_wall_fits(eq, w, θw, U, n, interpolate)
    spec = SpecularParams(ax, flip, use_eq, α_f, α_r, one(T))
    spec = interpolate ? _scale_specular(eq, _WallBlockSelect(Y), N, g, boff, spec, w, n, Val(W)) : spec
    ρw = ok ? _block_wall_density(eq, α, _WallBlockSelect(Yw), N, g, boff, w, n, Val(W)) : zero(T)
    return α, ρw, ok, spec
end

HyperCloudCore.wall_reduction_type(wd::_AnyDiffuse, ::BGKBlocks{D, W, T}) where {D, W, T} = _diffuse_params_type(wd, 1, D + 2, T)
@inline function HyperCloudCore.block_wall_reduce(wd::_AnyDiffuse, bk::BGKBlocks{D, W, T}, Y, N, nb, g, wall, Yw) where {D, W, T}
    eq = bk.eq
    n  = wall.normal
    w  = wall.velocity + _slip_velocity(wd, Val(D), T)
    # (a wall at the gas temperature: that of the interior distribution at the wall point, from its blocks)
    θw = _gas_wall(wd) ? _gas_theta(eq, block_moments(bk, Yw, N, nb, g)) : T(wd.temperature)
    α, ρw, ok, spec = _diffuse_block_parameters(wd, eq, θw, @inline(() -> block_moments(bk, Y, N, nb, g)),
                                               Y, Yw, N, g, 0, w, n, Val(W))
    return DiffuseBlockParams(SVector{1}(α), SVector{1}(ρw), SVector{1}(ok), _spec_field((spec,)))
end
# The component lookup for the specular share of the kernel form of a partial wall.
@inline _specular_blocks(::_AnyDiffuse, Y) = Y
@inline _specular_blocks(::_PartialDiffuse, Y) = _WallBlockSelect(Y)
@inline function HyperCloudCore.block_wall_apply(wd::_AnyDiffuse, bk::BGKBlocks{D, W, T}, U::State{W, T}, b::Int, prm::DiffuseBlockParams, wall, Y, N, nb, g) where {D, W, T}
    (@inbounds prm.ok[1]) || return U
    w = wall.velocity + _slip_velocity(wd, Val(D), T)
    return _diffuse_block(bk.eq, U, (b - 1) * W, prm.alpha[1], prm.rho_w[1], T(wd.accommodation), _species_spec(prm, 1),
                          _specular_blocks(wd, Y), N, g, 0, w, wall.normal)
end

HyperCloudCore.wall_reduction_type(wd::_AnyDiffuse, ::MixtureBlocks{D, W, T, NB, L}) where {D, W, T, NB, L} = _diffuse_params_type(wd, L, D + 2, T)
@inline function HyperCloudCore.block_wall_reduce(wd::_AnyDiffuse, mb::MixtureBlocks{D, W, T, NB, L}, Y, N, nb, g, wall, Yw) where {D, W, T, NB, L}
    mix = mb.mix
    n   = wall.normal
    w   = wall.velocity + _slip_velocity(wd, Val(D), T)
    # (a wall at the gas temperature: the mixture's at the wall point, from the blocks of the fit there)
    Tw  = _gas_wall(wd) ? _mixture_temperature(mix, species_block_moments(mb, Yw, N, nb, g)) : T(wd.temperature)
    # (the species' moments of the incident state: for the specular share of an accommodation below one only)
    moms = !_fully_diffuse(wd) && T(wd.accommodation) < one(T) ? species_block_moments(mb, Y, N, nb, g) : ntuple(@inline(_ -> zero(SVector{D + 2, T})), Val(L))
    res = ntuple(Val(L)) do s
        @inline
        boff = @inbounds mb.block_offsets[s]
        θw   = mix.kB * Tw / (@inbounds mix.masses[s])
        _select(mix.species, s) do sp
            @inline
            _diffuse_block_parameters(wd, sp, θw, @inline(() -> moms[s]), Y, Yw, N, g, boff, w, n, Val(W))
        end
    end
    return DiffuseBlockParams(SVector{L}(map(first, res)), SVector{L}(map(@inline(r -> r[2]), res)), SVector{L, Bool}(map(@inline(r -> r[3]), res)),
                              _spec_field(map(last, res)))
end
@inline function HyperCloudCore.block_wall_apply(wd::_AnyDiffuse, mb::MixtureBlocks{D, W, T}, U::State{W, T}, b::Int, prm::DiffuseBlockParams, wall, Y, N, nb, g) where {D, W, T}
    s, bl, boff = _species_block(mb, b)
    (@inbounds prm.ok[s]) || return U          # (a species without a wall Maxwellian is mirrored, the others are not: as the standard form)
    w     = wall.velocity + _slip_velocity(wd, Val(D), T)
    α, ρw, spec = (@inbounds prm.alpha[s]), (@inbounds prm.rho_w[s]), _species_spec(prm, s)
    return _select(@inline(sp -> _diffuse_block(sp, U, (bl - 1) * W, α, ρw, T(wd.accommodation), spec, Y, N, g, boff, w, wall.normal)), mb.mix.species, s)
end

# The kernel form of a fully diffuse wall reads no other block of a ghost (no specular share): a state split over devices
# gathers the mirrored rows of all blocks for each part's share of the ghosts only
HyperCloudCore.wall_apply_reads_blocks(::_FullDiffuse, eq) = false

# Select the species once, with static loads of its wall parameters inside the selected branch.
@inline function HyperCloudCore.block_wall_apply(wd::_PartialDiffuse, mb::MixtureBlocks{D, W, T, NB, L}, U::State{W, T}, b::Int,
                                                 prm::DiffuseBlockParams, wall, Y, N, nb, g) where {D, W, T, NB, L}
    s, bl, boff = _species_block(mb, b)
    w = wall.velocity + _slip_velocity(wd, Val(D), T)
    return _select(ntuple(@inline(i -> i), Val(L)), s) do i
        @inline
        @inbounds prm.ok[i] || return U
        @inbounds _diffuse_block(mb.mix.species[i], U, (bl - 1) * W, prm.alpha[i], prm.rho_w[i], T(wd.accommodation),
                                 _species_spec(prm, i), _specular_blocks(wd, Y), N, g, boff, w, wall.normal)
    end
end
