using WaterLily
using StaticArrays
using LinearAlgebra: tr,dot
import LinearAlgebra: cross

"""
    ForcePartitionMethod(sim::WaterLily.Simulation)

    A struct to compute the influence of the flow field on a body.
    - ϕ: potential field (allocates a new field)
    - σ: scalar field (points to `sim.flow.σ` to avoid allocating)
    - f: vector field (points to `sim.flow.f` to avoid allocating)
    - pois: poisson solver (points to `sim.pois` to avoid allocating)
    - body: body (points to `sim.body` to avoid allocating)
"""
struct ForcePartitionMethod{A,T,Sf<:AbstractArray{T},Vf<:AbstractArray{T}}
    ϕ    :: Sf
    σ    :: Sf
    f    :: Vf
    pois :: AbstractPoisson
    body :: AbstractBody
    src  :: Vector{CartesianIndex}  # cached body-band cells (|sdf| < 1)
    function ForcePartitionMethod(sim::AbstractSimulation;axis=1)
        @assert !(ndims(sim.flow.p)==2 && axis ∈ [3,4,5]) "Only 1, 2 and 6 are valid axis for 2D sims"
        ϕ,σ,f = copy(sim.flow.p),sim.flow.σ,sim.flow.f
        T = eltype(sim.flow.u)
        new{axis,T,typeof(ϕ),typeof(f)}(ϕ,σ,f,sim.pois,sim.body,_band_cells(sim.body,sim.flow.p,T,0))
    end
end
_band_cells(body,p,::Type{T},tᵢ) where T =
    [I for I in WaterLily.inside(p) if abs(sdf(body,loc(0,I,T),T(tᵢ))) < 1]

"""
    potential!(FPM::ForcePartitionMethod;axis,tᵢ)

    Compute the the influence potential of the body at time tᵢ for either
    the `:force` or the `:moment`.
"""
function potential!(FPM::ForcePartitionMethod{A,T},body;x₀=0,axis=nothing,tᵢ=0,scalar_fmm=false) where {A,T}
    @assert !(ndims(FPM.ϕ)==2 && axis ∈ [3,4,5]) "Only 1, 2 and 6 are valid axis for 2D sims"
    save_pressure!(FPM)
    isnothing(axis) && (axis=A)
    @inside FPM.pois.z[I] = source(body,loc(0,I,T),x₀,axis,tᵢ)
    if scalar_fmm
        # Refresh band-cell cache (handles moving bodies; sdf-based so axis-independent)
        cells = _band_cells(body, FPM.ϕ, T, tᵢ)
        resize!(FPM.src, length(cells)); FPM.src .= cells
        fill!(FPM.ϕ, 0)
        @inside FPM.ϕ[I] = FPM.pois.z[I]
        pfm_neumannBC!(FPM.pois.z, FPM.ϕ, FPM.src)
    end
    solver!(FPM.pois); pop!(FPM.pois.n)
    # @inside FPM.ϕ[I] = FPM.pois.x[I]
    # @inside FPM.pois.x[I] = FPM.σ[I]
    revert_pressure!(FPM)
end
potential!(FPM;kwargs...) = potential!(FPM,FPM.body;kwargs...) # for backward compatibility

"""
    source term for the potential, either force or moment depending on the axis
"""
source(body,x,x₀,axis,tᵢ) = axis ≤ 3 ? force(body,x,axis,tᵢ) : moment(body,x,x₀,(axis-1)%3+1,tᵢ)

"""
    force(body,x₀,i,tᵢ)

    Compute the the source term for the force influence potential
    of the body at time tᵢ.
"""
function force(body,x,i,tᵢ)
    dᵢ,nᵢ,_ = measure(body,x,tᵢ)
    WaterLily.kern(clamp(dᵢ,-1,1))*nᵢ[i] # i-component of the normal
end

"""
    moment(body,x,x₀,i,tᵢ)

    Compute the the source term for the moment influence potential
    of the body at time tᵢ around point x₀.
"""
function moment(body,x,x₀,i,tᵢ)
    dᵢ,nᵢ,_ = measure(body,x,tᵢ)
    WaterLily.kern(clamp(dᵢ,-1,1))*cross(i,(x.-x₀),nᵢ) # the normal moment
end
cross(i,a::SVector{2},b::SVector{2}) = a[1]*b[2]-a[2]*b[1]
cross(i,a::SVector{3},b::SVector{3}) = (j=i%3+1;k=(i+1)%3+1;a[j]*b[k]-a[k]*b[j])

"""
    Qcriterion(I::CartesianIndex,u)

    Compute the Q-criterion for a 2D/3D velocity field
"""
function Qcriterion(I,u)
    J = ∇u(I,u)
    S,Ω = (J+J')/2,(J-J')/2
    0.5*(tr(Ω*Ω')-tr(S*S'))
end
∇u(I::CartesianIndex{2},u) = @SMatrix [WaterLily.∂(i,j,I,u) for i ∈ 1:2, j ∈ 1:2]
∇u(I::CartesianIndex{3},u) = @SMatrix [WaterLily.∂(i,j,I,u) for i ∈ 1:3, j ∈ 1:3]

"""
    ∫2Qϕ!(::ForcePartitionMethod,::Flow,tᵢ,i,recompute=true)

    Compute the vorticity influence on the ith component of the force
    on the body at a time tᵢ.
    - FPM: ForcePartitionMethod
    - a: Flow
    - tᵢ: time, the default is the current time
    - i: component of the force
    - recompute: if true, the potential is recomputed (needed for moving geometries)
"""
function ∫2QϕdV!(FPM::ForcePartitionMethod,a::Flow,tᵢ=sum(a.Δt);
                 x₀=0,axis=nothing,recompute=true,T=promote_type(Float64,eltype(a.p)))
    @assert !(ndims(FPM.ϕ)==2 && axis ∈ [3,4,5]) "Only 1, 2 and 6 are valid axis for 2D sims"
    FPM.σ .= 0
    # get potential
    recompute && potential!(FPM;x₀=x₀,axis=axis,tᵢ=tᵢ)
    # compute the influence of the Q field
    @inside FPM.σ[I] = FPM.ϕ[I]*Qcriterion(I,a.u)
    # return the integral over the domain
    2sum(T,FPM.σ)
end

"""
    ∮UϕdS!(::ForcePartitionMethod,::Flow,tᵢ,i,recompute=true)

    Compute the kinematic influence on the `ith` component of the force.
    - FPM: ForcePartitionMethod
    - a: Flow
    - tᵢ: time, the default is the current time
    - i: component of the force
    - recompute: if true, the potential is recomputed (needed for moving geometries)
"""
function ∮UϕdS!(FPM::ForcePartitionMethod,a::Flow,tᵢ=sum(a.Δt);
                x₀=0,axis=nothing,recompute=true,T=promote_type(Float64,eltype(a.p)))
    @assert !(ndims(FPM.ϕ)==2 && axis ∈ [3,4,5]) "Only 1, 2 and 6 are valid axis for 2D sims"
    FPM.σ .= 0
    # get potential
    recompute && potential!(FPM;x₀=x₀,axis=axis,tᵢ=tᵢ)
    # compute the influence of kinematics
    @inside FPM.σ[I] = FPM.ϕ[I]*dUdtnds(I,FPM.body,tᵢ,eltype(a.p))
    # return the integral over the body
    sum(T,FPM.σ)
end
using ForwardDiff: derivative
@inline vbody(body::AbstractBody,x,t=0;fastd²=Inf) = measure(body,x,t;fastd²)[3]
@inline function dUdtnds(I,body,tᵢ,T)
    d,nᵢ,_ = measure(body, loc(0,I), tᵢ)
    aᵢ = derivative(tᵢ->vbody(body, loc(0,I), tᵢ), tᵢ)
    (nᵢ'*aᵢ)*WaterLily.kern(clamp(d,-1,1))
end

"""
    ∮ReωdS!(::ForcePartitionMethod,::Flow,tᵢ,i,recompute=true)

    Compute the viscous influence on the `ith` component of the force.
    - FPM: ForcePartitionMethod
    - a: Flow
    - tᵢ: time, the default is the current time
    - i: component of the force
    - recompute: if true, the potential is recomputed (needed for moving geometries)
"""
function ∮ReωdS!(FPM::ForcePartitionMethod{A,T},a::Flow{D},tᵢ=sum(a.Δt);
                 x₀=0,axis=nothing,recompute=true) where {A,T,D}
    @assert !(ndims(FPM.ϕ)==2 && axis ∈ [3,4,5]) "Only 1, 2 and 6 are valid axis for 2D sims"
    FPM.σ .= 0
    # get potential
    recompute && potential!(FPM;x₀=x₀,axis=axis,tᵢ=tᵢ)
    isnothing(axis) && (axis = A)
    e₁ = zeros(T,D); e₁[min((axis-1)%3+1,D)] = one(T); e₁ = SVector{D,T}(e₁)
    # compute the vorticity × normal; use explicit Val{1}/Val{2} so the GPU compiler
    # sees a compile-time constant instead of a runtime-dispatched Val{C}
    if axis ≤ 3  # force
        @WaterLily.loop FPM.σ[I] = a.ν*dot(ωxn(I,a.u,FPM.body,tᵢ),∇ϕ(I,FPM.ϕ).-e₁x(e₁,loc(0,I),x₀,Val{1}())) over I ∈ inside(FPM.σ)
    else          # moment
        @WaterLily.loop FPM.σ[I] = a.ν*dot(ωxn(I,a.u,FPM.body,tᵢ),∇ϕ(I,FPM.ϕ).-e₁x(e₁,loc(0,I),x₀,Val{2}())) over I ∈ inside(FPM.σ)
    end
    # return the integral over the body
    sum(promote_type(Float64,T),FPM.σ)
end

# term ê₁ for force calculation, returns ê₁
@inline @fastmath e₁x(e₁,x,x₀,::Val{1}) = e₁
# the term ê₁×(X-Xₔ) for the moment calculation, assuming ê₁ 2D is out of plane [0,0,1]
@inline @fastmath e₁x(e₁::SVector{2},x,x₀,::Val{2}) = SA[-(x[2]-x₀[2]), (x[1]-x₀[1])]
# full term in 3D
@inline @fastmath e₁x(e₁::SVector{3},x,x₀,::Val{2}) = cross(e₁,x-x₀)

# gradient of ϕ, 2D and 3D version
@inline @fastmath ∇ϕ(I::CartesianIndex{2},ϕ) = @SVector[WaterLily.∂(i,I,ϕ) for i ∈ 1:2]
@inline @fastmath ∇ϕ(I::CartesianIndex{3},ϕ) = @SVector[WaterLily.∂(i,I,ϕ) for i ∈ 1:3]

# compute ω×n at the body surface, 2D version
function ωxn(I::CartesianIndex{2},u,body,tᵢ)
    d,n,_ = measure(body,loc(0,I),tᵢ)
    ω = WaterLily.∂(2,1,I,u)-WaterLily.∂(1,2,I,u) # at cell center
    SA[-ω*n[2],ω*n[1]]*WaterLily.kern(clamp(d,-1,1))
end

# compute ω×n at the body surface, 3D version
function ωxn(I::CartesianIndex{3},u,body,tᵢ)
    d,n,_ = measure(body,loc(0,I),tᵢ)
    ω = WaterLily.ω(I,u) # at cell center
    cross(ω,n)*WaterLily.kern(clamp(d,-1,1))
end