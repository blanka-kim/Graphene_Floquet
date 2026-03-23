using Distributions

#? Distributions
begin

    function Fermi_Dirac_dist(E::Float64, mu::Float64, T::Float64)
    
        if T == 0.
            if E - mu > 0. 
                return 0.
            elseif E - mu < 0.
                return 1.
            else
                return 0.5
            end
        else
            return 1 / (exp((E - mu) / (T * 8.616e-5)) + 1)
        end

    end

    function Boltzmann_dist(E::Float64, mu::Float64, T::Float64)
        return exp(-(E - mu) / (T * 8.616e-5))
    end

    function Gaussian_dist(x::Float64, x0::Float64, sigma::Float64)
        return 1 / (sigma * sqrt(2pi)) * exp(-(x - x0)^2 / (2sigma^2))
        # return exp(-(x - x0)^2 / (2sigma^2))
    end

    function Smooth_Switching_on(x::Float64)
        if x < 0.
            return 0.
        elseif x < 1.
            return 3x^2 - 2x^3
        else
            return 1.
        end
    end

end


#? Driving and Probe fields
begin

    function Driving_field_Gaussian_pulse(t::Float64, t0::Float64, T_width::Float64, Omega::Float64, Lambda::Float64, tau_pol::Int)

        # t_eV = t / Hopping_G.t_eV_fs # 1fs -> 1eV⁻¹. eV와 곱해서 dimensionless가 되도록 하는 단위 변환
        T_period = Omega_to_period(Omega)
        T_sigma = T_width / (2sqrt(2log(2)))
        Gaussian_dist_max_1 = Gaussian_dist(t, t0, T_sigma) * (T_sigma * sqrt(2pi))

        return Lambda * Gaussian_dist_max_1 * [cos(2pi * t / T_period), tau_pol * sin(2pi * t / T_period)]

    end

    function Driving_field_Switching_on(t::Float64, T_switch::Float64, Omega::Float64, Lambda::Float64, tau_pol::Int)
        
        # t_eV = t / Hopping_G.t_eV_fs # 1fs -> 1eV⁻¹. eV와 곱해서 dimensionless가 되도록 하는 단위 변환
        T_period = Omega_to_period(Omega)

        # return Lambda * Smooth_Switching_on(t / T_switch) * [cos(2pi * t / T_period), tau_pol * sin(2pi * t / T_period)]
        return Lambda * [cos(2pi * t / T_period), tau_pol * sin(2pi * t / T_period)]

    end

    function Probe_field(t::Float64, T_switch_pr::Float64, Lambda_pr::Float64)
        return Lambda_pr * Smooth_Switching_on(t / T_switch_pr) * [1.0, 0.0]
    end

end

#? Matrix Hamiltonian
begin
    
    function Graphene_Continuum_0(k_array::Vector{Float64}, tau_z::Int)
        hvF = Hopping_G.hvF
        H = zeros(ComplexF64, 2, 2)
        H[1, 2] = hvF * (tau_z * k_array[1] - 1im * k_array[2])
        H[2, 1] = hvF * (tau_z * k_array[1] + 1im * k_array[2])
        return H
    end

    function Graphene_Driving(t::Float64, Lambda_t::Float64, Omega::Float64)
        hvF = Hopping_G.hvF
        T_period = Omega_to_period(Omega)
        Hdr = zeros(ComplexF64, 2, 2)
        Λ_array = Lambda_t * [cos(2pi * t / T_period), sin(2pi * t / T_period)]
        Hdr[1, 2] = hvF * (Λ_array[1] - 1im * Λ_array[2])
        Hdr[2, 1] = hvF * (Λ_array[1] + 1im * Λ_array[2])
        return Hdr
    end

    # function Graphene_Probing(t::Float64, Lambda_pr_t::Float64)
    #     hvF = Hopping_G.hvF
    #     Hprobe = zeros(ComplexF64, 2, 2)
    #     Λpr_array = Lambda_pr_t * [1., 0.]
    #     Hprobe[1, 2] = hvF * (Λpr_array[1] - 1im * Λpr_array[2])
    #     Hprobe[2, 1] = hvF * (Λpr_array[1] + 1im * Λpr_array[2])
    #     return Hprobe
    # end

    function Graphene_Continuum_t(t::Float64, k_array::Vector{Float64}, Gr_F_sys::Graphene_Floquet_system)

        tau_z = Gr_F_sys.tau_z
        tau_pol = Gr_F_sys.tau_pol
        Omega = Gr_F_sys.Omega
        Lambda = Gr_F_sys.Lambda
        Lambda_pr = Gr_F_sys.Lambda_pr
        t_peak = Gr_F_sys.t_peak
        T_width = Gr_F_sys.T_width
        T_sw = Gr_F_sys.T_sw
        T_sw_pr = Gr_F_sys.T_sw_pr
        is_driving_pulse = Gr_F_sys.is_driving_pulse # true for pulse, false for switching-on
        
        if is_driving_pulse
            Λ_vec_t = Driving_field_Gaussian_pulse(t, t_peak, T_width, Omega, Lambda, tau_pol)
        else
            Λ_vec_t = Driving_field_Switching_on(t, T_sw, Omega, Lambda, tau_pol)
        end
        
        Λpr_vec_t = Probe_field(t, T_sw_pr, Lambda_pr)

        return Graphene_Continuum_0(k_array + Λ_vec_t + Λpr_vec_t, tau_z)

        # Ht = Graphene_Continuum_0(k_array + Λ_vec_t + Λpr_vec_t, tau_z)
        # return Ht
        
    end

end