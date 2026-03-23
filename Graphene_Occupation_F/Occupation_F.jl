using LinearAlgebra
using QuantumOptics
using JLD2
# using Interpolations

model_name = string(ARGS[1])

include(model_name * "_Hamiltonian.jl")
include(model_name * "_Simulation.jl")
include(model_name * "_Master.jl")
include(model_name * "_Occupation_F.jl")
include(model_name * "_systems.jl")

begin

    # t_init = parse(Float64, ARGS[2])
    cyc_init = Int(parse(Int, ARGS[2]))
    cyc_num = Int(parse(Int, ARGS[3]))
    step_per_cyc = Int(parse(Int, ARGS[4]))

    Osc_cutoff = Int(parse(Int, ARGS[5]))

    hvF = Hopping_G.hvF

    k_start = parse(Float64, ARGS[6])
    k_end = parse(Float64, ARGS[7])
    k_num = Int(parse(Int, ARGS[8]))

    phi_start = parse(Float64, ARGS[9])
    phi_end = parse(Float64, ARGS[10])
    phi_num = Int(parse(Int, ARGS[11]))

    num_proc = Int(parse(Int, ARGS[12]))

    data_name = string(ARGS[13])

end

# filename = "15_Graphene_init_t=[0.0, 50.0]cyc_k=[0.0, 0.6, 2000.0]_Omega=0.2_Edr=2.6e7_T=0.0.jld2"
# filename = "11_Graphene_init_t=[0.0, 20000.0]cyc_k=[0.0, 0.2, 100.0]_Omega=0.8_Edr=8.0e7_T=0.08_T12=[30000.0, 60000.0].jld2"
filename = "11_Graphene_init_t=[0.0, 50000.0]cyc_k=[0.0, 0.2, 100.0]_Omega=0.8_Edr=2.0e8_T=0.08_T12=[30000.0, 60000.0].jld2"

path = joinpath("data_interpolation", filename)

@load(path, output_data, parameter_data, sys_data)
interpol_data_rho = output_data
interpol_k, interpol_phi = parameter_data
Gr_F_sys = sys_data

output_data = nothing
parameter_data = nothing
sys_data = nothing
GC.gc()

# Gr_F_sys.N_Floquet = 20
Gr_F_sys = Graphene_Floquet_system(
    Gr_F_sys.tau_z, Gr_F_sys.tau_pol,
    Gr_F_sys.mu, Gr_F_sys.T,
    Gr_F_sys.Omega, 20,
    Gr_F_sys.Edr, Gr_F_sys.Eprobe,
    Gr_F_sys.T1, Gr_F_sys.T2, Gr_F_sys.Tp,
    Gr_F_sys.t_peak, Gr_F_sys.T_width, Gr_F_sys.T_sw, Gr_F_sys.T_sw_pr,
    Gr_F_sys.is_driving_pulse
)


T_period = Gr_F_sys.T_period
# t_start = t_init
t_start = T_period * cyc_init
t_end = t_start + T_period * cyc_num
t_num = cyc_num * step_per_cyc + 1
t_range = collect(range(t_start, t_end, t_num))

k_range = collect(range(k_start, k_end, k_num))
phi_range = collect(range(phi_start, phi_end, phi_num))
iF_range = collect((-Osc_cutoff):1:(Osc_cutoff)) # Oscillation detecting cutoff

all_combinations = [[k_val, phi_val] for k_val in k_range, phi_val in phi_range]

basis_Gr = NLevelBasis(2)
state_A = nlevelstate(basis_Gr, 1)
state_B = nlevelstate(basis_Gr, 2)

function julia_GCclear()
    if (Sys.free_memory()/Sys.total_memory() < 0.2)
        GC.gc()
    end
end

function main()

    start_time = time()

    generate_log.generate_log_info()

    output_data_rhoF = zeros(ComplexF64, length(k_range), length(iF_range), 2) # k, i_Floquet, band_index

    l = ReentrantLock()

    completed_n = 0

    Threads.@threads for i in 1:1:length(all_combinations)

        julia_GCclear()

        hvk, phi = all_combinations[i]
        kvec = hvk * [cos(phi), sin(phi)] / hvF

        rho_0 = linear_interpolation(interpol_k, interpol_data_rho, hvk)[1]
        rho_0 = Operator(basis_Gr, rho_0 / tr(rho_0)) # normalize to Tr[rho_0] = 1

        t_out, rho_t = density_master_time_evolution(rho_0, vcat([t_start], t_range), kvec, Gr_F_sys)

        evals, evecs = eigen(Floquet_H(Graphene_Continuum, kvec, Gr_F_sys))
        evals = real.(evals)

        N_Floquet = Gr_F_sys.N_Floquet
        H_ranges = Gr_F_sys.H_ranges
        Omega = Gr_F_sys.Omega

        phi_F = [evecs[:, H_ranges[N_Floquet+1][1]], evecs[:, H_ranges[N_Floquet+1][2]]]

        rho_F_t = zeros(ComplexF64, length(t_out), 2, 2)
        for j in eachindex(t_out)
            # phi_F_t = [
            #     sum([phi_F[1][H_ranges[k + N_Floquet + 1]] * exp(-1im * k * (Omega*Hopping_G.eV_to_inv_fs) * t_out[j]) for k in (-N_Floquet):1:(N_Floquet)]),
            #     sum([phi_F[2][H_ranges[k + N_Floquet + 1]] * exp(-1im * k * (Omega*Hopping_G.eV_to_inv_fs) * t_out[j]) for k in (-N_Floquet):1:(N_Floquet)])
            # ]
            # UFt = hcat(phi_F_t[1], phi_F_t[2])
            UFt = hcat(
                sum([phi_F[1][H_ranges[k + N_Floquet + 1]] * exp(-1im * k * (Omega*Hopping_G.eV_to_inv_fs) * t_out[j]) for k in (-N_Floquet):1:(N_Floquet)]),
                sum([phi_F[2][H_ranges[k + N_Floquet + 1]] * exp(-1im * k * (Omega*Hopping_G.eV_to_inv_fs) * t_out[j]) for k in (-N_Floquet):1:(N_Floquet)])
            )
            rho_F_t[j, :, :] = UFt' * rho_t[j].data * UFt
        end

        current_data = zeros(ComplexF64, length(iF_range), 2)

        for j in eachindex(iF_range)

            current_data[j, :], err = Occupation_Floquet(
                hvk, iF_range[j], [t_start, t_end], t_out, rho_F_t;
                atol_setting = 1e-6, rtol_setting = 1e-6, max_iter_setting = Int(1e+6)
            )
            
        end

        completed_n += 1
        generate_log.SimpleLogging.@log_info("| $(completed_n)th res: [hvk, phi] = $(round.([hvk, phi], digits=3))| rho_F_vv[-1, 0, 1] = $(round.([current_data[j, 1] for j in (Osc_cutoff):(Osc_cutoff+2)], digits=3))")
        
        lock(l) do
            
            # output_data_rho[i_k, i_phi, :, :, :] .= current_data_rho
            # output_data_Ut[i_k, i_phi, :, :, :] .= current_data_Ut
            
            param_size = size(all_combinations)
            i_k = rem(i - 1, param_size[1]) + 1
            i_phi = div(i - 1, param_size[1]) + 1

            output_data_rhoF[i_k, :, :] .= current_data

        end
        
    end

    generate_log.SimpleLogging.@log_info("*****Time elapsed: $(round(time()-start_time, digits=2)) sec*****")

    generate_log.generate_data_file(output_data_rhoF, k_range, Gr_F_sys)


    generate_log.SimpleLogging.@log_notice("...FINISH CALCULATION*****")

end



if abspath(PROGRAM_FILE) == @__FILE__
    main()
end