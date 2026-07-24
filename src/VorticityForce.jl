using WaterLily

# impulse force due to vorticity
struct VortexImpulse{D,T,Vf<:AbstractArray{T}}
    ω  :: Vf
    Ix :: Array{T}
    time :: Array{T}
    function VortexImpulse(sim;axis=1)
        ωy = sim.flow.σ # we point to the flow arrays
        # initial impulse
        j,sgn = axis%2+1,(-1)^(axis+1) # 1->y, 2->xs
        @inside ωy[I] = sgn*WaterLily.curl(3,I,sim.flow.u)*WaterLily.loc(j,I)[j]
        Ix = [sum(ωy[inside(ωy)])]
        time = [sim_time(sim)]
        # return struct
        new{ndims(ωy),eltype(ωy),typeof(ωy)}(ωy,Ix,time)
    end
end

import WaterLily: @loop
function impulse!(Iω::VortexImpulse{2},sim;axis=1)
    j,sgn = axis%2+1,(-1)^(axis+1) # 1->y, 2->x
    @inside Iω.ω[I] = sgn*WaterLily.curl(3,I,sim.flow.u)*WaterLily.loc(j,I)[j]
    push!(Iω.time, sim_time(sim))
    push!(Iω.Ix, sum(Iω.ω[inside(Iω.ω)]))
    return (Iω.Ix[end]-Iω.Ix[end-1])/(Iω.time[end]-Iω.time[end-1])
end
# function impulse!(Iω::VortexImpulse{3},sim;axis=1)
#     j,sgn = axis%2+1,(-1)^(axis+1) # 1->y, 2->x
#     @loop Iω.ω[I] = WaterLily.curl(Ii,sim.flow.u)*WaterLily.loc(2,I)[2] over I in inside_u(Iω.ω)
#     push!(Iω.time,sim_time(sim))
#     push!(Iω.Ix, sum(ωy[inside(ωy)]))
#     return (Iω.Ix[end]-Iω.Ix[end-1])/(Iω.time[end]-Iω.time[end-1])
# end

function force(Iω::VortexImpulse)
    return (Iω.Ix[3:end].-Iω.Ix[1:end-2])./(Iω.time[3:end].-Iω.time[1:end-2])
end