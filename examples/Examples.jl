using WaterLily,StaticArrays,ForcePartition,Plots,CUDA

# circle and sphere, a bit offset to trigger shedding
circle(;L=32,Re=250,U=1,mem=Array,T=Float32) = Simulation((16L,8L),(U,0),L,ν=U*L/Re,body=AutoBody((x,t)->√sum(abs2,x.-4L.-4)-L/2),mem,T)
sphere(;L=32,Re=250,U=1,mem=Array,T=Float32) = Simulation((8L,4L,4L),(U,0,0),L;ν=U*L/Re,body=AutoBody((x,t)->√sum(abs2,x.-2L.-4)-L/2),mem,T)

# make simulation
sim = circle(L=64)

# construct FPM and compute potential
fpm = ForcePartitionMethod(sim)
potential!(fpm,fpm.body;tᵢ=0,axis=1)

# evolve the simulation
sim_gif!(sim;duration=40,step=0.2,verbose=true,
         clims=(-5,5),plotbody=true,remeasure=false)
# total force
force = -WaterLily.total_force(sim)
@inside sim.flow.σ[I] = WaterLily.curl(3,I,sim.flow.u)*sim.L/sim.U
flood(sim.flow.σ,clims=(-5,5))

# plot to check
R = inside(fpm.ϕ)
flood(fpm.ϕ[R],levels=11,filled=true)
xlims!(3sim.L,5sim.L); ylims!(3sim.L,5sim.L)

# gradient should be similar to potential flow solution, except the frame of reference we are in
@inside sim.flow.σ[I] = WaterLily.μ₀(sdf(sim.body,loc(1,I),0),1)*(1-WaterLily.∂(1,I,fpm.ϕ))
p1 = flood(sim.flow.σ[R],clims=(0,2),levels=11,filled=true,frame=:none,title="U-velocity")
xlims!(3sim.L,5sim.L); ylims!(3sim.L,5sim.L)

all(abs.(extrema(sim.flow.σ[3sim.L:5sim.L,3sim.L:5sim.L]).-[0,2]) .< 7e-2)

# @inside sim.flow.σ[I] = -ForcePartition.∇ϕ(I,fpm.ϕ)[2]
@inside sim.flow.σ[I] =  WaterLily.μ₀(sdf(sim.body,loc(2,I),0),1)*(-WaterLily.∂(2,I,fpm.ϕ))
p2 = flood(sim.flow.σ[R],clims=(-1,1),levels=11,filled=true,frame=:none,title="V-velocity")
xlims!(3sim.L,5sim.L); ylims!(3sim.L,5sim.L)

all(abs.(extrema(sim.flow.σ[3sim.L:5sim.L,3sim.L:5sim.L]) .- [-1,1]) .< 5e-2)

plot(p1,p2, layout = @layout [a b])
# savefig("potential_flow.png")

# test q-criterion
@inside sim.flow.σ[I] = ForcePartition.Qcriterion(I,sim.flow.u).*sim.L^2/sim.U
flood(sim.flow.σ,clims=(-6,6),cmap=:seismic,lw=0)
xlims!(3sim.L,7sim.L); ylims!(2sim.L,6sim.L)

# what is the influence field
@inside sim.flow.σ[I] = fpm.ϕ[I]*ForcePartition.Qcriterion(I,sim.flow.u)
flood(sim.flow.σ[R],clims=(-0.05,0.05),levels=31,cmap=:seismic)
xlims!(3sim.L,7sim.L); ylims!(2sim.L,6sim.L)

# Q-field influence
qϕ_1 = -∫2QϕdV!(fpm,sim.flow,20.0,axis=1,recompute=true)
vis_1 = ∮ReωdS!(fpm,sim.flow,20.0,axis=1,recompute=false)
qϕ_2 = -∫2QϕdV!(fpm,sim.flow,20.0,axis=2,recompute=true)
vis_2 = ∮ReωdS!(fpm,sim.flow,20.0,axis=2,recompute=true)
force_fpm = SA[qϕ_1+vis_1,qϕ_2+vis_2]
@show force
@show force_fpm

# make simulation
# sim = sphere(L=32)

# # construct FPM and compute potential
# fpm = ForcePartitionMethod(sim)
# potential!(fpm,fpm.body;tᵢ=0,axis=1)

# # evolve the simulation
# sim_step!(sim,1)
# @inside sim.flow.σ[I] = WaterLily.curl(3,I,sim.flow.u)*sim.L/sim.U
# flood(sim.flow.σ[:,:,Int(2sim.L+1)],clims=(-5,5))

# # check the influence field
# contourf(fpm.ϕ[:,:,Int(2sim.L+1)]',aspect_ratio=:equal,cmap=:seismic)
# contourf(fpm.ϕ[:,Int(2sim.L+1),:]',aspect_ratio=:equal,cmap=:seismic)

# # potential around a cylinder
# ϕ_cylinder(x,center,R) = (y=x.-center; r=√sum(abs2,y); θ=atan(y[2]/y[1]); ϕ = -R^3*cos(θ)/2r^2; return r< R ? 0 : ϕ)
# @inside sim.flow.σ[I] = ϕ_cylinder(loc(0,I),sim.L*2,sim.L/2)
# contourf(sim.flow.σ[:,:,Int(2sim.L+1)]',aspect_ratio=:equal,levels=11,filled=true,frame=:none,title="U-velocity")

# # gradient should be similar to potential flow solution, except the frame of reference we are in
# @inside sim.flow.σ[I] = 1-WaterLily.∂(1,I,fpm.ϕ)
# @inside sim.flow.σ[I] = ifelse(sdf(sim.body,loc(0,I),0)<0.01,NaN,sim.flow.σ[I])
# p1 = contourf(sim.flow.σ[:,:,Int(2sim.L+1)]',clims=(0,2),aspect_ratio=:equal,levels=11,filled=true,frame=:none,title="U-velocity")

# @inside sim.flow.σ[I] = -WaterLily.∂(2,I,fpm.ϕ)
# @inside sim.flow.σ[I] = ifelse(sdf(sim.body,loc(0,I),0)<0.01,NaN,sim.flow.σ[I])
# p2 = contourf(sim.flow.σ[:,:,Int(2sim.L+1)]',clims=(-1,1),aspect_ratio=:equal,levels=11,filled=true,frame=:none,title="V-velocity")
# plot(p1,p2, layout = @layout [a b])

# # qfield influence
# qϕ = -ForcePartition.∫2QϕdV!(fpm,sim.flow,recompute=false)/sim.L^2
# # total force
# force = -2WaterLily.pressure_force(sim)/sim.L^2