using OrdinaryDiffEq
using DiffEqCallbacks
using JumpProcesses
using Plots
using Distributions
using XLSX
using Polynomials
using DSP
using KernelDensity
using Statistics, StatsBase, Random
using JLD2, UnPack, DataFrames, CSV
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
p = (kOn1 = 0.35, kOff1 = 0.5, kOn2 = 4.093E-10, kOff2 = 54, kTr =300, kTl = 900, dM = 1.15, dG = 0.00365) #kOn2 = 1.6E-11
# ODEs
tspan = (0.0, 800)
function f!(du, u, p, t)
    du[1] = 0
    du[2] = 0
    du[3] = p.kTr*u[1]*(1-u[2]) - p.dM*u[3]
    du[4] = p.kTl*u[3] - p.dG*u[4]
    nothing
end

#Estimate Steady-state values mRNA/eGFP
#uRNA = p.kOn1/(p.kOn1+p.kOff1)*p.kTr/p.dM
#uGFP = uRNA*p.kTl/p.dG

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

# Copy priors from BF simulation (Oringal SDs)
#kOn and kOff
ukOn = Normal(0.35,0.5*0.35) # standard deviation raised to 20%. estimated from Suter et al. paper that used/measured kon and koff values (no reported standard deviation)
ukOff = Normal(0.5,0.5*0.5)
# kTrOff
ukOff2 = Normal(54, 7.2)
# kTr and kTl
g_scale = 75^2/900  #adjusted from 265^2/500  115^2/475
g_shape = 900/g_scale
ukTl = Gamma(g_shape,g_scale)
kTl_x = 0:01:1500
kTl_y = pdf.(ukTl,kTl_x)
plot(kTl_x, kTl_y, ylabel="PDF",xlabel="kTl")

kTr_g_scale = 25^2/300
kTr_g_shape =300/kTr_g_scale
ukTrg = Gamma(kTr_g_shape,kTr_g_scale)
kTr_x = 0:01:1000
kTr_y = pdf.(ukTrg ,kTr_x)
plot(kTr_x, kTr_y, label="kTrS", ylabel="PDF", xlabel="kTrS (Hr^-1)")

#dM and dG
udM = Normal(1.15,0.2*1.15)
dM_x = -1:0.01:4
dM_y = pdf.(udM,dM_x)
plot(dM_x,dM_y, ylabel="PDF", xlabel="dM")

udG_ln = LogNormal(-5.7,0.42)


# function to sample > 0
function bounded_sample_min0(distribution)
    while true
        sample = rand(distribution)
        if 0 <= sample
            return sample
        end
    end
end



# Function to sample with a min and maximum value
function bounded_sample(distribution, max_value, min_value)
    while true
        sample = rand(distribution)
        if min_value <= sample <= max_value
            return sample
        end
    end
end

#Setup for simulation loop
sim_sumstats_list = Vector{Float64}[];
simn_sumstats_list = Vector{Float64}[];
sim_params_list = Vector{Float64}[];
sim_GFP=Vector{Float64}[];
simn_GFP=Vector{Float64}[];
#plot();

t = round.(collect(0:215).*0.33334, digits=2)
@time for i in 1:100000
    if (i % 100)==0
        println(i)
    end 
    kOn1_new = bounded_sample_min0(ukOn)
    kOff1_new = bounded_sample_min0(ukOff)
    kOff2_new = bounded_sample_min0(ukOff2)
    kOn2_new = 7.583E-12*kOff2_new
    kTr_new = bounded_sample(ukTrg, 1250, 100)
    kTl_new = bounded_sample(ukTl, 1250, 250)
    dM_new = bounded_sample(udM, 1.65, 0.75)
    dG_new = bounded_sample_min0(udG_ln)

    u0_new = zeros(Float64, 4)
    p1 = (kOn1 = kOn1_new, kOff1 = kOff1_new, kOn2 = kOn2_new, kOff2 = kOff2_new, kTr = kTr_new, kTl = kTl_new,dG = dG_new, dM = dM_new)
    
    tspan = (0.0,800.0)
    save_time = 0.0:0.333:800.0
    save_func = (u, t, integrator) -> deepcopy(u)
    saved_values = SavedValues(Float64, Vector{Float64})
    cb = SavingCallback(save_func, saved_values; saveat=save_times)
    oprob = ODEProblem(f!, u0_new, tspan, p1)
    joprob = JumpProblem(oprob, Direct(), crj1, crj2)
    sol = solve(joprob, Tsit5(), saveat=0.333, callback = cb, save_everystep=false, save_start=false, save_end=false) #changed to 0.333 hrs to match measured data
    saved_t = saved_values.t 
    saved_u = saved_values.saveval
    U = hcat(saved_u...)
    mRNA = U[3,:][end-215:end]
    GFPo = U[4,:][end-215:end]/1000000 #Changed to get values from indexes corresponding to past 1000hrs (steady state) now that there are 3x as many points saved in simulation output (only storing 216 data points) 
    # summary statistics of output w/o noise 
    omGFP = mean(GFPo)
    pfit = Polynomials.fit(0:length(GFPo)-1, GFPo, 1)
    trend = pfit.(0:length(GFPo)-1)
    GFPdt = GFPo .- trend
    GFPf = GFPdt .+ omGFP
    k1_mRNA = mean(mRNA) # save average mRNA level over time
    k1 = mean(GFPf)
    k2 = var(GFPf)
    k3 = mean((GFPf.-k1).^3)
    k4 = mean((GFPf.-k1).^4) .- 3*k2^2
    k5 = mean((GFPf.-k1).^5) - 10*k3*k2
    cv = k2/k1
    pw = welch_pgram(GFPf)
    ps = pw.power[2:11]
    params_list = Float64[kOn1_new, kOff1_new, kOff2_new, kTr_new, kTl_new, dM_new, dG_new]
    #params_flist = Float64[kOn1_new, kOff1_new, kOn2, kOff2, kTr_new, kTl_new, dM_new, dG_new]
    #push!(sim_GFP,GFP)
    push!(sim_params_list, params_list)
    #push!(sim_params_flist, params_flist)
    sim_sumstats = Float64[k1_mRNA,k1,k2,k3,k4,k5,ps...]
    push!(sim_sumstats_list, sim_sumstats)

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
    #plot!(sol, idxs=4, label="GFP $i")
    push!(simn_sumstats_list,simn_sumstats)
    #push!(simn_GFP,GFPN) # Don't comment out if you want to plot traces later
end

# plot simulation outputs
#plot!(legend=:false)
#savefig(joinpath(dir_path, "FullSimOutput.png"))
#plot(t,sim_GFP,legend=:false,xlabel="Time (hrs)",ylabel="#GFP Molecules (10^6)")
#savefig(joinpath(dir_path, "SimOutput.png"))
plot(t,simn_GFP,legend=:false,xlabel="Time (hrs)",ylabel="#GFP Molecules (10^6)")
#savefig(joinpath(dir_path, "SimOutputN.png"))
plot(simn_GFP[1:100])
# save simulation outputs
sim_sumstats=[];
simn_sumstats=[];
params_list = [];
sim_sumstats = reduce(vcat,transpose.(sim_sumstats_list))
simn_sumstats = reduce(vcat,transpose.(simn_sumstats_list))
params_list = reduce(vcat,transpose.(sim_params_list))
jldsave("Simulations/FB_Rev_Sim2/FB_Rev_Sim_BFPriors_100k_JA4.jld2"; sim_sumstats,simn_sumstats,params_list) #rename savefile after each run

# assembling all the datasets
@unpack sim_sumstats,simn_sumstats,params_list = jldopen("Simulations/FB_0Dox_50k_kOff2_1.jld2")
sim_stats_all, simn_stats_all, params_list_all = sim_sumstats,simn_sumstats,params_list
@unpack sim_sumstats,simn_sumstats,params_list = jldopen("Simulations/FB_0Dox_50k_kOff2_2.jld2")
sim_stats_all = vcat(sim_stats_all,sim_sumstats)
simn_stats_all = vcat(simn_stats_all, simn_sumstats)
params_list_all = vcat(params_list_all,params_list)

@unpack sim_sumstats,simn_sumstats,params_list = jldopen("Simulations/FB_0Dox_50k_kOff2_3.jld2")
sim_stats_all = vcat(sim_stats_all,sim_sumstats)
simn_stats_all = vcat(simn_stats_all, simn_sumstats)
params_list_all = vcat(params_list_all,params_list)

@unpack sim_sumstats,simn_sumstats,params_list = jldopen("Simulations/FB_0Dox_50k_kOff2_4.jld2")
sim_stats_all = vcat(sim_stats_all,sim_sumstats)
simn_stats_all = vcat(simn_stats_all, simn_sumstats)
params_list_all = vcat(params_list_all,params_list)

@unpack sim_sumstats,simn_sumstats,params_list = jldopen("Simulations/FB_0Dox_50k_kOff2_5.jld2")
sim_stats_all = vcat(sim_stats_all,sim_sumstats)
simn_stats_all = vcat(simn_stats_all, simn_sumstats)
params_list_all = vcat(params_list_all,params_list)

@unpack sim_sumstats,simn_sumstats,params_list = jldopen("Simulations/FB_0Dox_50k_kOff2_6.jld2")
sim_stats_all = vcat(sim_stats_all,sim_sumstats)
simn_stats_all = vcat(simn_stats_all, simn_sumstats)
params_list_all = vcat(params_list_all,params_list)

@unpack sim_sumstats,simn_sumstats,params_list = jldopen("Simulations/FB_0Dox_50k_kOff2_7.jld2")
sim_stats_all = vcat(sim_stats_all,sim_sumstats)
simn_stats_all = vcat(simn_stats_all, simn_sumstats)
params_list_all = vcat(params_list_all,params_list)

@unpack sim_sumstats,simn_sumstats,params_list = jldopen("Simulations/FB_0Dox_50k_kOff2_8.jld2")
sim_stats_all = vcat(sim_stats_all,sim_sumstats)
simn_stats_all = vcat(simn_stats_all, simn_sumstats)
params_list_all = vcat(params_list_all,params_list)

@unpack sim_sumstats,simn_sumstats,params_list = jldopen("Simulations/FB_0Dox_50k_kOff2_9.jld2")
sim_stats_all = vcat(sim_stats_all,sim_sumstats)
simn_stats_all = vcat(simn_stats_all, simn_sumstats)
params_list_all = vcat(params_list_all,params_list)

@unpack sim_sumstats,simn_sumstats,params_list = jldopen("Simulations/FB_0Dox_50k_kOff2_10.jld2")
sim_stats_all = vcat(sim_stats_all,sim_sumstats)
simn_stats_all = vcat(simn_stats_all, simn_sumstats)
params_list_all = vcat(params_list_all,params_list)

jldsave("Simulations/FB_0Dox_500k_kOff2.jld2"; sim_stats_all,simn_stats_all,params_list_all)
# visualize parameter distributions sampled during the simulations
#histogram(params[:,1], bins=200,xlabel="kOn",ylabel="counts",label="Mean:$(round(mean(params[:,1]), digits=2))")
#savefig(joinpath(dir_path, "kOn.png"))
#histogram(params[:,2], bins=200,xlabel="kOff",ylabel="counts",label="Mean:$(round(mean(params[:,2]), digits=2))")
#savefig(joinpath(dir_path, "kOff.png"))
#histogram(params[:,3], bins=200,xlabel="kTr",ylabel="counts",label="Mean:$(round(mean(params[:,3]), digits=2))")
#savefig(joinpath(dir_path, "kTr.png"))
#histogram(params[:,4], bins=200,xlabel="kTl",ylabel="counts",label="Mean:$(round(mean(params[:,4]), digits=2))")
#savefig(joinpath(dir_path, "kTl.png"))
#histogram(params[:,5], bins=200,xlabel="dG",ylabel="counts",label="Mean:$(round(mean(params[:,5]), digits=4))")
#savefig(joinpath(dir_path, "kdG.png"))


#plot(ex_sumstats[:,3],ex_sumstats[:,2], seriestype=:scatter, color=:red, xlabel="Variance", ylabel="Mean",label="exp")
#plot!(simn_sumstats[:,3],simn_sumstats[:,2], seriestype=:scatter, color=:grey, xlabel="Variance", ylabel="Mean",label="sim")

#plot(ex_sumstats[:,3],ex_sumstats[:,1], seriestype=:scatter, color=:red, xlabel="Variance", ylabel="Slope",label="exp")
#plot!(simn_sumstats[:,3],simn_sumstats[:,1], seriestype=:scatter, color=:grey, xlabel="Variance", ylabel="Slope",label="sim")

# compare summary statistic distributions of experimental and simulated + noise data
@unpack ex_sumstats = jldopen("TL2ss NonInd Ex Sumstats.jld2");
plot();
bins=200
#Mean
min_edge = min(minimum(simn_sumstats[:,1]), minimum(ex_sumstats[:,2]))
max_edge = max(maximum(simn_sumstats[:,1]), maximum(ex_sumstats[:,2]))
bin_edges = range(min_edge, max_edge, length=bins)
histogram(ex_sumstats[:,2], color=:red, normalize=:probability,  bins=bin_edges, alpha=0.8, label="Exp Temp Mean")
histogram!(simn_sumstats[:,1], color=:grey, normalize=:probability, bins=bin_edges, alpha=0.8, label="Sim Temp Mean", ylabel="Probability", xlabel="Temporal Mean of GFP # (10^6)") #,ylim=(0,0.125),xlim=(0,20)
#savefig(joinpath(dir_path, "MeanHistExp_vs_Sim_Broken.png"))
# Variance
min_edge = min(minimum(simn_sumstats[:,2]), minimum(ex_sumstats[:,3]))
max_edge = max(maximum(simn_sumstats[:,2]), maximum(ex_sumstats[:,3]))
bin_edges = range(min_edge, max_edge, length=bins)
histogram(ex_sumstats[:,3], color=:red, normalize=:probability,  bins=bin_edges, alpha=0.5, label="Exp Temp Vars")
histogram!(simn_sumstats[:,2], color=:grey, normalize=:probability, bins=bin_edges, alpha=0.5, label="Sim Temp Vars", ylabel="Probability", xlabel="Temporal Variance of GFP # (10^6)") #,ylim=(0,0.125),xlim=(0,20)
#savefig(joinpath(dir_path, "VarHistExp_vs_Sim_Broken.png.png"))
#k3 - skewness
min_edge = min(minimum(simn_sumstats[:,3]), minimum(ex_sumstats[:,4]))
max_edge = max(maximum(simn_sumstats[:,3]), maximum(ex_sumstats[:,4]))
bin_edges = range(min_edge, max_edge, length=bins)
histogram(ex_sumstats[:,4], color=:red, normalize=:probability, bins=bin_edges, alpha=0.5, label="Exp k3")
histogram!(simn_sumstats[:,3], color=:grey, normalize=:probability, bins=bin_edges, alpha=0.5, label="Sim k3", ylabel="Probability", xlabel="k3") #, ylim=(0,0.20), xlim=(-30,50)
#savefig(joinpath(dir_path, "SkewExp_vs_Sim_Broken.png"))
#k4 - Kurtosis
min_edge = min(minimum(simn_sumstats[:,4]), minimum(ex_sumstats[:,5]))
max_edge = max(maximum(simn_sumstats[:,4]), maximum(ex_sumstats[:,5]))
bin_edges = range(min_edge, max_edge, length=bins)
histogram(ex_sumstats[:,5],  color=:red, normalize=:probability, bins=bin_edges, alpha=0.5, label="Exp k4")
histogram!(simn_sumstats[:,4], color=:grey, normalize=:probability, bins=bin_edges, alpha=0.5, label="Sim k4", ylabel="Probability", xlabel="k4") #, ylim=(0,0.20), xlim=(-500,250)
#savefig(joinpath(dir_path, "KurtExp_vs_Sim_Broken.png"))

#k5
min_edge = min(minimum(simn_sumstats[:,5]), minimum(ex_sumstats[:,6]))
max_edge = max(maximum(simn_sumstats[:,5]), maximum(ex_sumstats[:,6]))
bin_edges = range(min_edge, max_edge, length=bins)
histogram(ex_sumstats[:,6],  color=:red, normalize=:probability, bins=bin_edges, alpha=0.5, label="Exp k5")
histogram!(simn_sumstats[:,5], color=:grey, normalize=:probability, bins=bin_edges, alpha=0.5, label="Sim k5", ylabel="Probability", xlabel="k5") #, ylim=(0,0.20),xlim=(-10000,5000)
savefig(joinpath(dir_path, "K5Exp_vs_Sim_Broken.png"))

#power spectrum
# bin1
min_edge = min(minimum(simn_sumstats[:,6]), minimum(ex_sumstats[:,7]))
max_edge = max(maximum(simn_sumstats[:,6]), maximum(ex_sumstats[:,7]))
bin_edges = range(min_edge, max_edge, length=bins)
histogram(ex_sumstats[:,7], color=:red, normalize=:probability, bins=bin_edges, alpha=0.5, label="Exp k6")
histogram!(simn_sumstats[:,6], color=:grey, normalize=:probability, bins=bin_edges, alpha=0.5, label="Sim k6", ylabel="Probability", xlabel="k6") #, ylim=(0,0.085),xlim=(0,10)
savefig(joinpath(dir_path, "PS1Exp_vs_Sim_Broken.png"))

# bin2
min_edge = min(minimum(simn_sumstats[:,7]), minimum(ex_sumstats[:,8]))
max_edge = max(maximum(simn_sumstats[:,7]), maximum(ex_sumstats[:,8]))
bin_edges = range(min_edge, max_edge, length=bins)
histogram(ex_sumstats[:,8], color=:red, normalize=:probability, bins=bin_edges, alpha=0.5, label="Exp k7")
histogram!(simn_sumstats[:,7], color=:grey, normalize=:probability, bins=bin_edges, alpha=0.5, label="Sim k7", ylabel="Probability", xlabel="k7") #, ylim=(0,0.1),xlim=(0,3)
savefig(joinpath(dir_path, "PS2Exp_vs_Sim_Broken.png"))

# bin3
min_edge = min(minimum(simn_sumstats[:,8]), minimum(ex_sumstats[:,9]))
max_edge = max(maximum(simn_sumstats[:,8]), maximum(ex_sumstats[:,9]))
bin_edges = range(min_edge, max_edge, length=bins)
histogram(ex_sumstats[:,9], color=:red, normalize=:probability, bins=bin_edges, alpha=0.5, label="Exp k8")
histogram!(simn_sumstats[:,8], color=:grey, normalize=:probability, bins=bin_edges, alpha=0.5, label="Sim k8", ylabel="Probability", xlabel="k8") #, ylim=(0,0.1),xlim=(0,2.25)
savefig(joinpath(dir_path, "PS3Exp_vs_Sim_Broken.png"))


min_edge = min(minimum(simn_sumstats[:,9]), minimum(ex_sumstats[:,10]))
max_edge = max(maximum(simn_sumstats[:,9]), maximum(ex_sumstats[:,10]))
bin_edges = range(min_edge, max_edge, length=bins)
histogram(ex_sumstats[:,10], color=:red, normalize=:probability, bins=bin_edges, alpha=0.5, label="Exp k9")
histogram!(simn_sumstats[:,9], color=:grey, normalize=:probability, bins=bin_edges, alpha=0.5, label="Sim k9", ylabel="Probability", xlabel="k9") #, ylim=(0,0.1),xlim=(0,1.75)
savefig(joinpath(dir_path, "PS4Exp_vs_Sim_Broken.png"))


min_edge = min(minimum(simn_sumstats[:,10]), minimum(ex_sumstats[:,11]))
max_edge = max(maximum(simn_sumstats[:,10]), maximum(ex_sumstats[:,11]))
bin_edges = range(min_edge, max_edge, length=bins)
histogram(ex_sumstats[:,11], color=:red, normalize=:probability, bins=bin_edges, alpha=0.5, label="Exp k10")
histogram!(simn_sumstats[:,10], color=:grey, normalize=:probability, bins=bin_edges, alpha=0.5, label="Sim k10", ylabel="Probability", xlabel="k10") #, ylim=(0,0.1),xlim=(0,1.75)
savefig(joinpath(dir_path, "PS5Exp_vs_Sim_Broken.png"))


min_edge = min(minimum(simn_sumstats[:,11]), minimum(ex_sumstats[:,12]))
max_edge = max(maximum(simn_sumstats[:,11]), maximum(ex_sumstats[:,12]))
bin_edges = range(min_edge, max_edge, length=bins)
histogram(ex_sumstats[:,12], color=:red, normalize=:probability, bins=bin_edges, alpha=0.5, label="Exp k11")
histogram!(simn_sumstats[:,11], color=:grey, normalize=:probability, bins=bin_edges, alpha=0.5, label="Sim k11", ylabel="Probability", xlabel="k11") #, ylim=(0,0.225),xlim=(0,3)
savefig(joinpath(dir_path, "PS6Exp_vs_Sim_Broken.png"))


min_edge = min(minimum(simn_sumstats[:,12]), minimum(ex_sumstats[:,13]))
max_edge = max(maximum(simn_sumstats[:,12]), maximum(ex_sumstats[:,13]))
bin_edges = range(min_edge, max_edge, length=bins)
histogram(ex_sumstats[:,13], color=:red, normalize=:probability, bins=bin_edges, alpha=0.5, label="Exp k12")
histogram!(simn_sumstats[:,12], color=:grey, normalize=:probability, bins=bin_edges, alpha=0.5, label="Sim k12", ylabel="Probability", xlabel="k12") #, ylim=(0,0.175),xlim=(0,1.25)
savefig(joinpath(dir_path, "PS7Exp_vs_Sim_Broken.png"))


min_edge = min(minimum(simn_sumstats[:,13]), minimum(ex_sumstats[:,14]))
max_edge = max(maximum(simn_sumstats[:,13]), maximum(ex_sumstats[:,14]))
bin_edges = range(min_edge, max_edge, length=bins)
histogram(ex_sumstats[:,14], color=:red, normalize=:probability, bins=bin_edges, alpha=0.5, label="Exp k13")
histogram!(simn_sumstats[:,13], color=:grey, normalize=:probability, bins=bin_edges, alpha=0.5, label="Sim k13", ylabel="Probability", xlabel="k13") #, ylim=(0,0.175),xlim=(0,1.25)
savefig(joinpath(dir_path, "PS8Exp_vs_Sim_Broken.png"))


min_edge = min(minimum(simn_sumstats[:,14]), minimum(ex_sumstats[:,15]))
max_edge = max(maximum(simn_sumstats[:,14]), maximum(ex_sumstats[:,15]))
bin_edges = range(min_edge, max_edge, length=bins)
histogram(ex_sumstats[:,15], color=:red, normalize=:probability, bins=bin_edges, alpha=0.5, label="Exp k14")
histogram!(simn_sumstats[:,14], color=:grey, normalize=:probability, bins=bin_edges, alpha=0.5, label="Sim k14", ylabel="Probability", xlabel="k14") #, ylim=(0,0.185),xlim=(0,1.85)
savefig(joinpath(dir_path, "PS9Exp_vs_Sim_Broken.png"))


min_edge = min(minimum(simn_sumstats[:,15]), minimum(ex_sumstats[:,16]))
max_edge = max(maximum(simn_sumstats[:,15]), maximum(ex_sumstats[:,16]))
bin_edges = range(min_edge, max_edge, length=bins)
histogram(ex_sumstats[:,16], color=:red, normalize=:probability, bins=bin_edges, alpha=0.5, label=" Exp k15")
histogram!(simn_sumstats[:,15], color=:grey, normalize=:probability, bins=bin_edges, alpha=0.5, label="Sim k15", ylabel="Probability", xlabel="k15") #, ylim=(0,0.225),xlim=(0,2)
savefig(joinpath(dir_path, "PS10Exp_vs_Sim_Broken.png"))
