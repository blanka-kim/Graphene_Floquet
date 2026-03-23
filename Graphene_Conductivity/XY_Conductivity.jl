using LinearAlgebra
using QuantumOptics
using JLD2

model_name = string(ARGS[1])
data_name = string(ARGS[2])

if data_name == "XY_inter"
    conductivity_name = "_Conductivity_Inter.jl"
elseif data_name == "XY_intra"
    conductivity_name = "_Conductivity_Intra.jl"
end
include(model_name * "_Hamiltonian.jl")
include(model_name * conductivity_name)
include(model_name * "_systems.jl")

begin

    Osc_cutoff = Int(parse(Int, ARGS[3]))

    hvF = Hopping_G.hvF

    k_start = parse(Float64, ARGS[4])
    k_end = parse(Float64, ARGS[5])
    k_num = Int(parse(Int, ARGS[6]))

    omega_1 = parse(Float64, ARGS[7])
    inv_eta = parse(Float64, ARGS[8])
    eta = 1 / (inv_eta * Hopping_G.fs_to_inv_eV)

    num_proc = Int(parse(Int, ARGS[9]))

end


# filename = "14_Graphene_rho_F_t=10cyc_k=[0.0, 0.6, 2000.0]_phi=[0.0, 0.0, 1.0]_Osc_cutoff=10_Omega=0.2_Edr=2.6e7.jld2"
# filename = "14_Graphene_rho_F_t=10cyc_k=[0.0, 1.5, 2000.0]_phi=[0.0, 0.0, 1.0]_Osc_cutoff=10_Omega=1.0_Edr=2.6e7.jld2"

# filename = "15_Graphene_rho_F_t=10cyc_k=[0.0, 0.7, 500.0]_phi=[0.0, 0.0, 1.0]_Osc_cutoff=4_Omega=1.0_Edr=2.6e7.jld2"
# filename = "15_Graphene_rho_F_t=10cyc_k=[0.95, 1.05, 1000.0]_phi=[0.0, 0.0, 1.0]_Osc_cutoff=4_Omega=1.0_Edr=2.6e7.jld2"
# filename = "15_Graphene_rho_F_t=10cyc_k=[1.45, 1.55, 1000.0]_phi=[0.0, 0.0, 1.0]_Osc_cutoff=4_Omega=1.0_Edr=2.6e7.jld2"

# filename = "16_Graphene_rho_F_t=10cyc_k=[0.0, 0.7, 500.0]_phi=[0.0, 0.0, 1.0]_Osc_cutoff=4_Omega=1.0_Edr=2.6e7.jld2"
# filename = "16_Graphene_rho_F_t=10cyc_k=[0.95, 1.05, 1000.0]_phi=[0.0, 0.0, 1.0]_Osc_cutoff=4_Omega=1.0_Edr=2.6e7.jld2"
filename = "11_Graphene_rho_F_t=20cyc_k=[0.0, 0.2, 200.0]_phi=[0.0, 0.0, 1.0]_Osc_cutoff=2_Omega=0.8_Edr=8.0e7.jld2"
filename = "11_Graphene_rho_F_t=20cyc_k=[0.0, 0.2, 200.0]_phi=[0.0, 0.0, 1.0]_Osc_cutoff=2_Omega=0.8_Edr=2.0e8.jld2"
path = joinpath("data_interpolation", filename)

@load(path, output_data, parameter_data, sys_data)
interpol_data_rho = output_data
interpol_k = parameter_data
Gr_F_sys = sys_data

output_data = nothing
parameter_data = nothing
sys_data = nothing
GC.gc()

k_range = collect(range(k_start, k_end, k_num + 1))
k_limit_range = [[k_range[i], k_range[i+1]] for i in 1:k_num]
n_range = collect(0:1:Osc_cutoff)

all_combinations = [[k_limit_val, n_val] for k_limit_val in k_limit_range, n_val in n_range]

function julia_GCclear()
    if (Sys.free_memory()/Sys.total_memory() < 0.2)
        GC.gc()
    end
end

function main()

    start_time = time()

    generate_log.generate_log_info()

    output_data_conductivity = zeros(Float64, k_num, Osc_cutoff + 1, 2) # k, i_Floquet, Re/Im

    l = ReentrantLock()

    completed_n = 0

    Threads.@threads for i in 1:1:length(all_combinations)

        julia_GCclear()

        hvk_limit, n_Osc = all_combinations[i]
        k_limit = hvk_limit / hvF

        result, err = xy_conductivity_isotropic(
            Graphene_Continuum, Graphene_Continuum_x, Graphene_Continuum_y,
            k_limit, n_Osc, Gr_F_sys,
            Gr_F_sys.mu, Gr_F_sys.T,
            omega_1, eta
        )

        completed_n += 1
        generate_log.SimpleLogging.@log_info("| $(completed_n)th res: n_Osc = $(Int(n_Osc)), k_limit = $(round.(hvk_limit, digits=3)) | Re σxy = $(round.([result[1], err[1]], digits=5))")

        lock(l) do

            param_size = size(all_combinations)
            i_klim = rem(i - 1, param_size[1]) + 1
            i_n = div(i - 1, param_size[1]) + 1

            output_data_conductivity[i_klim, i_n, :] .= result
            
        end
        
    end

    generate_log.SimpleLogging.@log_info("*****Time elapsed: $(round(time()-start_time, digits=2)) sec*****")

    generate_log.generate_data_file(output_data_conductivity, [k_limit_range, n_range], Gr_F_sys)


    generate_log.SimpleLogging.@log_notice("...FINISH CALCULATION*****")

end



if abspath(PROGRAM_FILE) == @__FILE__
    main()
end