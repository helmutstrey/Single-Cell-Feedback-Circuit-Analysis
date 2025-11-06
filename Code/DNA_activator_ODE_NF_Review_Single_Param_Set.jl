using OrdinaryDiffEq
using DiffEqCallbacks
using JumpProcesses
using Plots
using Distributions
using XLSX
using Polynomials
using DSP
using KernelDensity
using Statistics, StatsBase
using JLD2, UnPack
using Polynomials

# Define Jump Processes
rate1(u, p, t) = p.kOn1 * (1-u[1]) + p.kOff1 * u[1] # 1 is RNA Polymerase Bound
rate2(u, p, t) = p.kOn2 * (u[4])^2 * (1-u[2]) + p.kOff2 * u[2] # 1 is TetR Bound
affect1!(integrator) = (integrator.u[1] = (integrator.u[1] + 1.0 ) % 2)
affect2!(integrator) = (integrator.u[2] = (integrator.u[2] + 1.0 ) % 2)
crj1 = ConstantRateJump(rate1, affect1!)
crj2 = VariableRateJump(rate2, affect2!)

save_times = 0.0:0.333:800.0
save_func = (u, t, integrator) -> deepcopy(u)
saved_values = SavedValues(Float64, Vector{Float64})
cb = SavingCallback(save_func, saved_values; saveat=save_times)
# mean of each prior distribution
p = (kOn1 = 0.35, kOff1 = 0.5, kOn2 = 4.093E-10, kOff2 = 54, kTr =300, kTl = 900, dM = 1.15, dG = 0.00365)
# ODEs
tspan = (0.0, 800)
function f!(du, u, p, t)
    du[1] = 0
    du[2] = 0
    du[3] = p.kTr*u[1]*(1-u[2]) - p.dM*u[3]
    du[4] = p.kTl*u[3] - p.dG*u[4]
    nothing
end


# Zero Starting Condition
u0 = [0, 0, 0, 0]
# Simulation
oprob = ODEProblem(f!, u0, tspan, p)
joprob = JumpProblem(oprob, Direct(), crj1, crj2)
@time sol = solve(joprob, Tsit5(),saveat=0.333, callback = cb, save_everystep=false,save_start=false, save_end=false)
saved_t = saved_values.t 
saved_u = saved_values.saveval
U = hcat(saved_u...)

# Simulation (w/o sampling) results
plot(U[1,:], label = ["DNAA(t)"], xlabel = "t")
plot(U[2,:], label = ["DNA(t)"], xlabel = "t")
plot(U[1,:] .* (1 .- U[2,:]),label = ["production on"],xlabel = "t")
plot(U[3,:], label = ["RNA"], xlabel = "t")
plot(U[3,:][end-215:end], label = ["RNA"], xlabel = "t")
plot(U[4,:]/1000000,label = ["GFP"], xlabel = "t")
plot(U[4,:][end-215:end]/1000000,label = ["GFP"], xlabel = "t")
GFP = U[4,:][end-215:end]/1000000
omGFP = mean(GFP)
pfit = Polynomials.fit(0:length(GFP)-1, GFP, 1)
trend = pfit.(0:length(GFP)-1)
GFP = GFP .- trend
GFPf = GFP .+ omGFP
mean(GFPf)
plot(GFPf)
k1o =()
k1o = mean(GFPf)

#add noise
y=()
y = 0.0000492*(k1o^2) + 0.0102*k1o + 0.0685
noise = y.*randn(216)
GFPN = GFPf+noise
plot(GFPN)
plot!(GFPf)


sim_sumstats_list = Vector{Float64}[];
simn_sumstats_list = Vector{Float64}[];
sim_params_list = Vector{Float64}[];
sim_GFP=Vector{Float64}[];
simn_GFP=Vector{Float64}[];

plot();
@time for i in 1:10000
    if (i % 100)==0
        println(i)
    end 

    kOn1_new = 0.35
    kOff1_new = 0.5
    kOn2_new = 4.093E-10
    kOff2_new = 54
    kTr_new =300
    kTl_new = 900
    dM_new = 1.15
    dG_new = 0.00365

    u0_new = zeros(Float64, 4)
    p1 = (kOn1 = kOn1_new, kOff1 = kOff1_new, kOn2 = kOn2_new, kOff2 = kOff2_new, kTr = kTr_new, kTl = kTl_new,dG = dG_new, dM = dM_new)

                            
    tspan = (0.0,800.0)
    save_time = 0.0:0.333:800.0
    save_func = (u, t, integrator) -> deepcopy(u)
    saved_values = SavedValues(Float64, Vector{Float64})
    cb = SavingCallback(save_func, saved_values; saveat=save_times)
    oprob = ODEProblem(f!, u0_new, tspan, p1)
    joprob = JumpProblem(oprob, Direct(), crj1, crj2)
    sol = solve(joprob, Tsit5(),saveat=0.333, callback = cb, save_everystep=false, save_start=false, save_end=false) #changed to 0.333 hrs to match measured data
    saved_t = saved_values.t 
    saved_u = saved_values.saveval
    U = hcat(saved_u...)
    GFPo = U[4,:][end-215:end]/1000000 #Changed to get values from indexes corresponding to past 1000hrs (steady state) now that there are 3x as many points saved in simulation output (only storing 216 data points) 
    # summary statistics of output w/o noise 
    omGFP = mean(GFPo)
    pfit = Polynomials.fit(0:length(GFPo)-1, GFPo, 1)
    trend = pfit.(0:length(GFPo)-1)
    GFPdt = GFPo .- trend
    GFPf = GFPdt .+ omGFP
    k1 = mean(GFPf)
    k2 = var(GFPf)
    k3 = mean((GFPf.-k1).^3)
    k4 = mean((GFPf.-k1).^4) .- 3*k2^2
    k5 = mean((GFPf.-k1).^5) - 10*k3*k2
    pw = welch_pgram(GFPf)
    ps = pw.power[2:11]
    params = Float64[kOn1_new, kOff1_new, kOff2_new, kTr_new, kTl_new, dM_new, dG_new]
    push!(sim_GFP,GFPf)
    push!(sim_params_list,params)
    sim_sumstats = Float64[k1,k2,k3,k4,k5,ps...]
    push!(sim_sumstats_list,sim_sumstats)

    k1o =()
    k1o = mean(GFPf)

    #add noise
    y=()
    y = 0.0000492*(k1o^2) + 0.0102*k1o + 0.0685
    noise = y.*randn(216)
    GFPN = GFPf+noise
    k1n = mean(GFPN)
    k2n = var(GFPN)
    k3n = mean((GFPN.-k1n).^3)
    k4n = mean((GFPN.-k1n).^4) .- 3*k2n^2
    k5n = mean((GFPN.-k1n).^5) - 10*k3n*k2n
    pwn = welch_pgram(GFPN)
    psn = pwn.power[2:11]
    simn_sumstats = Float64[k1n,k2n,k3n,k4n,k5n,psn...]
    #plot!(sol, idxs=3, label="GFP $i")
    push!(simn_sumstats_list,simn_sumstats)
    push!(simn_GFP,GFPN)
end

plot(simn_GFP[1:1000], legend=false)

sim_sumstats=[];
simn_sumstats=[];
sim_sumstats = reduce(vcat,transpose.(sim_sumstats_list))
simn_sumstats = reduce(vcat,transpose.(simn_sumstats_list))
params = reduce(vcat,transpose.(sim_params_list))
jldsave("C:/Users/jrazu/Documents/GitHub/BPJ_SGC_Sim_Analysis/Simulations/FB_Rev_Sim2/NF_Rev_10k_1paramset_SumStats_Params"; sim_sumstats,simn_sumstats,params)
simn_GFP_m = reduce(vcat,transpose.(simn_GFP))
sim_GFP_m = reduce(vcat,transpose.(sim_GFP))
jldsave("C:/Users/jrazu/Documents/GitHub/BPJ_SGC_Sim_Analysis/Simulations/FB_Rev_Sim2/NF_Rev_10k_1paramset_traces"; sim_GFP_m,simn_GFP_m)