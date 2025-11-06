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

rate(u, p, t) = p.kOn * (1-u[1]) + p.kOff * u[1]
affect!(integrator) = (integrator.u[1] = (integrator.u[1] + 1 ) % 2)
crj = ConstantRateJump(rate, affect!)

p = (kOn = 0.35, kOff = 0.5, kTr =300, kTl = 900, dM = 1.15, dG = 0.00365)
tspan = (0.0, 2000.0)
save_times = 0.0:0.333:2000.0
save_func = (u, t, integrator) -> deepcopy(u)
saved_values = SavedValues(Float64, Vector{Float64})
cb = SavingCallback(save_func, saved_values; saveat=save_times)
function f!(du, u, p, t)
    du[1] = 0
    du[2] = p.kTr*u[1] - p.dM*u[2]
    du[3] = p.kTl*u[2] - p.dG*u[3]
    nothing
end

uRNA = p.kOn/(p.kOn+p.kOff)*p.kTr/p.dM
uGFP = uRNA*p.kTl/p.dG
u0 = [0, uRNA, uGFP]
oprob = ODEProblem(f!, u0, tspan, p)
joprob = JumpProblem(oprob, Direct(), crj)

@time sol = solve(joprob, Tsit5(),saveat=0.333, callback = cb, save_everystep=false, save_start=false, save_end=false)
saved_t = saved_values.t 
saved_u = saved_values.saveval
U = hcat(saved_u...)
GFP = U[3,:][end-215:end]/1000000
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

    kOn_new = 0.35
    kOff_new = 0.5
    kTr_new = 300
    kTl_new = 900
    dM_new = 1.15
    dG_new = 0.00365

    u0RNA_new = kOn_new/(kOn_new+kOff_new)*kTr_new/dM_new
    u0GFP_new = kTl_new*u0RNA_new/dG_new
    u0_new = [0,u0RNA_new,u0GFP_new]
    p1 = (kOn = kOn_new,kOff = kOff_new,kTr = kTr_new,kTl = kTl_new,dG = dG_new, dM = dM_new)

                            
    tspan = (0.0,2000.0)
    oprob = ODEProblem(f!, u0_new, tspan, p1)
    joprob = JumpProblem(oprob, Direct(), crj)
    sol = solve(joprob, Tsit5(),saveat=0.333, callback = cb, save_everystep=false, save_start=false, save_end=false) #changed to 0.333 hrs to match measured data
    saved_t = saved_values.t 
    saved_u = saved_values.saveval
    U = hcat(saved_u...)
    GFPo = U[3,:][end-215:end]/1000000 #Changed to get values from indexes corresponding to past 1000hrs (steady state) now that there are 3x as many points saved in simulation output (only storing 216 data points) 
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
    params = Float64[ kOn_new, kOff_new, kTr_new, kTl_new, dM_new, dG_new]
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

plot(simn_GFP[1:5000], legend=false)

sim_sumstats=[];
simn_sumstats=[];
sim_sumstats = reduce(vcat,transpose.(sim_sumstats_list))
simn_sumstats = reduce(vcat,transpose.(simn_sumstats_list))
params = reduce(vcat,transpose.(sim_params_list))
jldsave("C:/Users/jrazu/Documents/GitHub/BPJ_SGC_Sim_Analysis/StreyCats/Broken Feedback Circuit/BF_Review_Sims2/BF_Rev_10k_1paramset_SumStats_Params"; sim_sumstats,simn_sumstats,params)
simn_GFP_m = reduce(vcat,transpose.(simn_GFP))
sim_GFP_m = reduce(vcat,transpose.(sim_GFP))
jldsave("C:/Users/jrazu/Documents/GitHub/BPJ_SGC_Sim_Analysis/StreyCats/Broken Feedback Circuit/BF_Review_Sims2/BF_Rev_10k_1paramset_traces"; sim_GFP_m,simn_GFP_m)