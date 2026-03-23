using Printf
using Memento
using LinearAlgebra
using Dates
using DelimitedFiles
using JLD2


##### systems


module generate_log #module: generating the log file in log directory
    using DelimitedFiles
    using JLD2

    # @show LOAD_PATH
    include("SimpleLogging.jl")
    include(Main.model_name * "_Hamiltonian.jl")
    import .SimpleLogging

    function generate_filename()
        Gr_F_sys = Main.Gr_F_sys
        fn_1 = "$(Main.num_proc)_$(Main.model_name)_$(Main.data_name)_t=$(Main.cyc_num)cyc_k=$([Main.k_start, Main.k_end, Main.k_num])_phi=$([Main.phi_start, Main.phi_end, Main.phi_num])_Osc_cutoff=$(Main.Osc_cutoff)"
        fn_2 = "_Omega=$(Gr_F_sys.Omega)_Edr=$(Gr_F_sys.Edr)"
        return fn_1 * fn_2
    end

    my_module_path = joinpath(pwd(),"test log")
    if  !(my_module_path ∈ LOAD_PATH)
        push!(LOAD_PATH, my_module_path)
    end

    function generate_log_info()
        filename = joinpath(@__DIR__, "log", "$(generate_filename()).log")
        SimpleLogging.init_logger(;filename=filename)
        SimpleLogging.@log_notice("*****PRINT INPUT PARAMETRS")
        SimpleLogging.@log_info("nodename = $(Int(Main.num_proc))")
        SimpleLogging.@log_info("model_name = $(Main.model_name)")
        SimpleLogging.@log_info("[cyc_init, cyc_num, step_per_cyc] = $([Main.cyc_init, Main.cyc_num, Main.step_per_cyc])")
        SimpleLogging.@log_info("k = $([Main.k_start, Main.k_end, Main.k_num])")
        SimpleLogging.@log_info("phi = $([Main.phi_start, Main.phi_end, Main.phi_num])")
        SimpleLogging.@log_info("Oscillation_cutoff = $(Main.Osc_cutoff)")
        Gr_F_sys = Main.Gr_F_sys
        SimpleLogging.@log_info("[Omega, Edr, Eprobe, mu, T, N_F] = [$(Gr_F_sys.Omega), $(Gr_F_sys.Edr), $(Gr_F_sys.Eprobe), $(Gr_F_sys.mu), $(Gr_F_sys.T), $(Gr_F_sys.N_Floquet)]")
        SimpleLogging.@log_info("DrivingPulse = $(Gr_F_sys.is_driving_pulse), [T1, T2, Tp] = [$(Gr_F_sys.T1), $(Gr_F_sys.T2), $(Gr_F_sys.Tp)]")
        SimpleLogging.@log_info("[t_peak, T_width, T_switch, T_sw_pr] = [$(Gr_F_sys.t_peak), $(Gr_F_sys.T_width), $(Gr_F_sys.T_sw), $(Gr_F_sys.T_sw_pr)]")
        SimpleLogging.@log_notice("*****BEGIN CALCULATION...")
        nothing
    end

    function generate_data_file(output_data, parameter_data, sys_data)
        filename = generate_filename()
        path = joinpath(@__DIR__, "data", "$(filename).jld2")
        @save(path,
            output_data,
            parameter_data,
            sys_data
        )
        SimpleLogging.@log_info("*****DATA FILE SAVED TO $(joinpath("data", "$(filename).jld2"))")
        nothing
    end

end
