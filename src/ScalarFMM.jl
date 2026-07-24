# Scalar free-space direct-sum solver for the FPM influence potential ϕ.
#
# The standard potential! solve uses ∂ϕ/∂n = 0 at domain walls (Neumann-zero),
# which is only exact as r → ∞.  This module replaces those BCs with the
# correct far-field values:
#
#   ∂ϕ_free/∂n(x_wall) = ∫ (n · (x-y)) / K * f(y) dV
#
# where f = kern(d)·n_i is the FPM body-surface source and K is the
# normalisation of the free-space Green's function gradient:
#
#   G_{2D}(r) = ln|r|/(2π)  →  ∂G/∂x_i = r_i / (2π|r|²)
#   G_{3D}(r) = -1/(4π|r|) →  ∂G/∂x_i = r_i / (4π|r|³)
#
# The source kern(d)·n_i is a thin surface distribution (width ≈ 2 cells).
# A tree/FMM is inaccurate for such concentrated sources because the coarse-
# level restriction smears the band over large cells, misplacing the source.
# A direct sum is both exact and fast: with N_src ≈ 2πR source cells and
# N_tgt ≈ 4N_domain boundary cells, the cost is O(N_src × N_tgt) ≈ O(L²)
# — negligible for L ≤ 256.  A proper FMM with multipole expansions would be
# needed for L > 256 or 3D cases with large bodies.
#
# GPU note: the computation always runs on the CPU; pois.z is transferred
# back to the device after the correction is computed.

using StaticArrays
using WaterLily: δ

# ─── NTuple inside helper (WaterLily's inside only accepts AbstractArray) ─────
_inside(N::NTuple; buff=1) = CartesianIndices(map(n -> 1+buff:n-buff, N))

# ─── Green's function gradient kernels ────────────────────────────────────────
# ∂G/∂x_i at target x relative to source y, for separation r = x - y.
@inline pfm_weighted(r::SVector{2,T}, S, i, f) where T = @inbounds(f[S]) * r[i] / (r'r) / T(2π)
@inline pfm_weighted(r::SVector{3,T}, S, i, f) where T = @inbounds(f[S]) * r[i] / √(r'r)^3 / T(4π)

# ─── Wall-face position offset ────────────────────────────────────────────────
# The face between ghost (T.I[i]=1 or N[i]) and interior is offset by ±0.5.
pfm_shifted(T::CartesianIndex{N}, i) where N =
    SVector{N,Float32}(ntuple(j -> j==i ? (T.I[i]==1 ? 0.5f0 : -0.5f0) : 0f0, N))

# ─── Boundary face targets ────────────────────────────────────────────────────
# Returns CartesianIndex{nd+1} where the last component encodes the
# wall-normal direction i, and spatial components index the ghost/boundary row.
function pfm_targets(f::Array)
    N = size(f); nd = length(N)
    vcat([CartesianIndex(T.I..., i)
          for i in 1:nd
          for s in (1, N[i])
          for T in CartesianIndices(ntuple(k -> k==i ? (s:s) : (2:N[k]-1), nd))]...)
end

# ─── Direct-sum Neumann correction ────────────────────────────────────────────
# Computes the correction array z_corr (on CPU) to be added to pois.z.
# f_source must be a CPU Array with ghost cells zeroed.
function pfm_correction(f_source::Array, src=nothing)
    nd = ndims(f_source); N = size(f_source)
    # Use cached band cells when provided; fall back to full interior scan
    cands = isnothing(src) ? _inside(N) : src
    sources = [(S, f_source[S]) for S in cands if !iszero(f_source[S])]
    z_corr = zero(f_source)
    isempty(sources) && return z_corr
    for Ti in pfm_targets(f_source)
        i, I = last(Ti), Base.front(Ti)
        lower = I.I[i] == 1
        x = pfm_shifted(I, i) + SVector{nd,Float32}(I.I)   # face position
        val = zero(Float32)
        for (S, fS) in sources
            r = x - SVector{nd,Float32}(S.I)
            val += nd==2 ? fS*r[i]/(r'r)/Float32(2π) : fS*r[i]/√(r'r)^3/Float32(4π)
        end
        I_adj = lower ? I + δ(i,I) : I - δ(i,I)
        z_corr[I_adj] += lower ? val : -val
    end
    z_corr
end

# ─── Top-level: add FMM Neumann correction to pois.z ─────────────────────────
# Handles CPU and GPU arrays: computation runs on CPU, correction is transferred
# back to the device via copyto! before the multigrid solve.
function pfm_neumannBC!(z, f_source, src=nothing)
    f_cpu = Array(f_source)               # ensure source is on CPU
    corr  = pfm_correction(f_cpu, src)    # direct sum on CPU
    tmp   = similar(z, size(corr)...)
    copyto!(tmp, corr)                    # transfer to same device as z
    z .+= tmp
end
