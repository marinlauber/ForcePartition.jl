using WaterLily, ForcePartition, StaticArrays, Test, CUDA

# Standard 2D cylinder simulation: body centred at (5L,5L) in a 10L×10L domain
circle(; L=32, Re=250, U=1, T=Float32, mem=Array) = Simulation(
    (10L,10L), (U,0), L; ν=U*L/Re,
    body=AutoBody((x,t)->√sum(abs2, x.-5L)-L÷2), T, mem
)
# Tight domain: body centred in an n×L square; walls are (n/2 - 0.5)L from the surface
tight_circle(n; L=32, U=1, T=Float32, mem=Array) = Simulation(
    (n*L,n*L), (U,0), L; ν=U*L/250,
    body=AutoBody((x,t)->√sum(abs2, x.-(n*L÷2))-L÷2), T, mem
)

backends = [Array]
if CUDA.functional()
    try
        CuArray(zeros(Float32, 4))  # probe actual GPU allocation
        push!(backends, CuArray)
    catch e
        @warn "GPU backend unavailable, skipping CuArray tests: $e"
    end
end

@testset "ForcePartition.jl" begin

    @testset "Qcriterion" begin
        N = 16
        u = zeros(N+2, N+2, 2)
        I = CartesianIndex(N÷2, N÷2)

        # solid-body rotation u=(-y,x): S=0, tr(ΩΩᵀ)=2 → Q=1
        apply!((i,x) -> i==1 ? -x[2] : x[1], u)
        @test ForcePartition.Qcriterion(I, u) ≈ 1.0 atol=1e-10

        # uniform flow u=(1,0): J=0 → Q=0
        apply!((i,x) -> i==1 ? 1.0 : 0.0, u)
        @test ForcePartition.Qcriterion(I, u) ≈ 0.0 atol=1e-10

        # pure shear u=(y,0): ||S||²=||Ω||² → Q=0
        apply!((i,x) -> i==1 ? x[2] : 0.0, u)
        @test ForcePartition.Qcriterion(I, u) ≈ 0.0 atol=1e-10
    end

    for backend in backends
        @testset "$(backend) backend" begin

            @testset "ForcePartitionMethod constructor" begin
                sim = circle(L=16, mem=backend)
                @test_throws AssertionError ForcePartitionMethod(sim; axis=3)
                @test_throws AssertionError ForcePartitionMethod(sim; axis=4)
                @test_throws AssertionError ForcePartitionMethod(sim; axis=5)
                @test_nowarn ForcePartitionMethod(sim; axis=1)
                @test_nowarn ForcePartitionMethod(sim; axis=2)
                @test_nowarn ForcePartitionMethod(sim; axis=6)
            end

            @testset "potential! accuracy" begin
                L = 32
                sim = circle(; L, mem=backend)
                fpm = ForcePartitionMethod(sim)

                # standard solve (Neumann-zero wall BCs)
                potential!(fpm; tᵢ=0, axis=1)
                @inside sim.flow.σ[I] = WaterLily.μ₀(sdf(sim.body,loc(1,I),0f0),1f0) * (1f0 - WaterLily.∂(1,I,fpm.ϕ))
                lo, hi = extrema(sim.flow.σ[3L:7L, 3L:7L])
                @test abs(lo)       < 0.25
                @test abs(hi - 2f0) < 0.25

                # FMM solve (free-space Neumann BCs)
                # Note: at L=32 with a 10L×10L domain the body is 5L from the walls,
                # so the finite-domain BC error is already small (~0.01 at the wall).
                # The dominant 25% gradient error is BDIM smoothing at the interface,
                # not wall BCs. FMM matters mainly in tighter domains or at larger L.
                potential!(fpm; tᵢ=0, axis=1, scalar_fmm=true)
                @inside sim.flow.σ[I] = WaterLily.μ₀(sdf(sim.body,loc(1,I),0f0),1f0) * (1f0 - WaterLily.∂(1,I,fpm.ϕ))
                lo_fmm, hi_fmm = extrema(sim.flow.σ[3L:7L, 3L:7L])
                @test abs(lo_fmm)       < 0.25
                @test abs(hi_fmm - 2f0) < 0.25

                # sign test: ϕ > 0 upstream and ϕ < 0 downstream of the body
                ϕ = Array(fpm.ϕ)  # copy to host for scalar indexing (needed for CuArray)
                @test ϕ[CartesianIndex(2L, 5L)] > 0   # upstream stagnation side
                @test ϕ[CartesianIndex(8L, 5L)] < 0   # downstream wake side
            end

            @testset "FMM: domain-size invariance" begin
                # The Neumann problem for ϕ is unique only up to a constant, so absolute
                # values differ between domains. The gradient ∂ϕ/∂x IS unique and should
                # be domain-independent. BC gradient error scales as (R/2d)²:
                #   3L domain: d=L, R=L/2 → error ≈ (1/4)² ≈ 6%  (comparable to BDIM at L=32)
                # FMM should halve this; standard solve shows visible drift vs the 10L reference.
                L = 32
                off = 3L÷4    # 0.75L = 1.5R upstream of body center

                # 10L reference: BC error negligible (<< BDIM floor)
                sim_ref   = circle(; L, mem=backend)
                fpm_ref   = ForcePartitionMethod(sim_ref)
                potential!(fpm_ref; tᵢ=0, axis=1, scalar_fmm=true)
                I_ref     = CartesianIndex(5L - off, 5L)
                @inside sim_ref.flow.σ[I] = WaterLily.∂(1, I, fpm_ref.ϕ)
                ∂ϕ_ref    = Array(sim_ref.flow.σ)[I_ref]

                # 3L tight domain
                sim_tight = tight_circle(3; L, mem=backend)
                fpm_tight = ForcePartitionMethod(sim_tight)
                I_tight   = CartesianIndex(3L÷2 - off, 3L÷2)

                potential!(fpm_tight; tᵢ=0, axis=1, scalar_fmm=true)
                @inside sim_tight.flow.σ[I] = WaterLily.∂(1, I, fpm_tight.ϕ)
                ∂ϕ_fmm    = Array(sim_tight.flow.σ)[I_tight]

                potential!(fpm_tight; tᵢ=0, axis=1)
                @inside sim_tight.flow.σ[I] = WaterLily.∂(1, I, fpm_tight.ϕ)
                ∂ϕ_std    = Array(sim_tight.flow.σ)[I_tight]

                # FMM gradient matches 10L reference within BDIM floor (~10%)
                @test abs(∂ϕ_fmm - ∂ϕ_ref) / (abs(∂ϕ_ref) + eps(Float32)) < 0.10
                # Standard solve on tight domain has larger gradient drift
                @test abs(∂ϕ_std - ∂ϕ_ref) > abs(∂ϕ_fmm - ∂ϕ_ref)
            end

            @testset "static body: kinematic force = 0" begin
                sim = circle(; L=16, mem=backend)
                fpm = ForcePartitionMethod(sim)
                potential!(fpm; tᵢ=0, axis=1)
                @test abs(∮UϕdS!(fpm, sim.flow; recompute=false)) < 1e-5
            end

            @testset "zero vorticity: viscous surface term = 0" begin
                # fresh sim: u = uniform freestream → curl(u) = 0 everywhere
                sim = circle(; L=16, mem=backend)
                fpm = ForcePartitionMethod(sim)
                potential!(fpm; tᵢ=0, axis=1)
                @test abs(∮ReωdS!(fpm, sim.flow; recompute=false)) < 1e-6
            end

            @testset "force partition consistency" begin
                L = 32
                sim = circle(; L, Re=250, mem=backend)
                fpm = ForcePartitionMethod(sim)
                while sim_time(sim) < 2.0
                    sim_step!(sim; remeasure=false)
                end
                # reference forces (factor 2 for Cd normalization, matching FPM output scale)
                F_p = -2WaterLily.pressure_force(sim)[1]
                F_ν = -2WaterLily.viscous_force(sim)[1]
                # FPM contributions
                F_ω = -∫2QϕdV!(fpm, sim.flow; recompute=true)
                F_σ = -∮ReωdS!(fpm, sim.flow; recompute=false)
                # vorticity term ≈ pressure force; total FPM ≈ total direct force
                @test abs(F_ω - F_p) / (abs(F_p) + eps(Float32)) < 0.25
                @test abs((F_ω + F_σ) - (F_p + F_ν)) / (abs(F_p + F_ν) + eps(Float32)) < 0.25
            end

        end # backend testset
    end # backend loop

end
