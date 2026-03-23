using LinearAlgebra
using Bessels

module Hopping_G

    const tAB = 2.7
    const a = 1.42
    const d = 3.35
    const hvF = 3tAB * a / 2 # 5.751 eV⋅Å, 0.2eV ~ hvF * 0.035Å⁻¹

    const fs_to_inv_eV = 1.519116
    const eV_to_inv_fs = 1.519116

    const R = [a*[cos(0.), sin(0.)], a*[cos(2pi/3), sin(2pi/3)], a*[cos(4pi/3), sin(4pi/3)]]

    const κ = 1.0
    const Coulomb_energy = 180.96 / (2κ) # eV * Å

    const qe = 1.602e-19
    const hbar = 6.626e-34 / (2pi)

end

mutable struct Graphene_Floquet_system

    # model_name::String
    tau_z::Int # valley index
    tau_pol::Int # polarization of CPL R/L
    mu::Float64 # chemical potential, eV
    T::Float64 # temperature, K
    Omega::Float64 # Driving Frequency, eV
    T_period::Float64 # Driving Period, fs
    N_Floquet::Int
    Edr::Float64 # Driving field, V/m
    Eprobe::Float64 # Probe field, V/m
    Lambda::Float64 # Driving Amplitude, Å⁻¹
    Lambda_pr::Float64 # Probe Amplitude, Å⁻¹
    H_F_size::Int
    H_ranges::Vector{UnitRange{Int64}}
    T1::Float64
    T2::Float64
    Tp::Float64
    t_peak::Float64 # Driving pulse peak time
    T_width::Float64 # Driving pulse width
    T_sw::Float64 # Switching parameter of Driving
    T_sw_pr::Float64 # Switching parameter of Probing
    is_driving_pulse::Bool # Determine driving type

    function Graphene_Floquet_system(
        # model_name::String,
        tau_z::Int, tau_pol::Int,
        mu::Float64, T::Float64,
        Omega::Float64, N_Floquet::Int,
        Edr::Float64, Eprobe::Float64,
        T1::Float64, T2::Float64, Tp::Float64,
        t_peak::Float64, T_width::Float64, T_sw::Float64, T_sw_pr::Float64,
        is_driving_pulse::Bool
    )

        H_F_size = 2 * (2N_Floquet + 1)
        H_ranges = [(2i-1):(2i) for i in 1:(2N_Floquet + 1)]

        T_period = Omega_to_period(Omega)

        Lambda = Edr / Omega * 1e-10 # eA₀/ħ = eE₀/ħΩ, Å⁻¹
        Lambda_pr = Eprobe / Omega * 1e-10 # eA₀/ħ = eE₀/ħΩ, Å⁻¹

        return new(
            # model_name,
            tau_z, tau_pol,
            mu, T,
            Omega, T_period,
            N_Floquet,
            Edr, Eprobe, Lambda, Lambda_pr,
            H_F_size, H_ranges,
            T1, T2, Tp,
            t_peak, T_width, T_sw, T_sw_pr,
            is_driving_pulse
        )
        
    end

end

function eV_to_fs(E_eV::Float64)
    return 1 / (E_eV * 1.519116)
end

function eV_to_sec(E_eV::Float64)
    return 1 / (E_eV * 1.519116e+15)
end

function Omega_to_period(Omega::Float64)
    return 2pi / (Omega * 1.519116)
end

function Bessel_norm_angle(Lambda::Float64, r_ij::Vector{Float64})
        
    theta_ij = angle(r_ij[1] + 1im * r_ij[2])
    z = Lambda * norm(r_ij)

    return z, theta_ij

end

function Graphene_Lattice(k_array::Vector{Float64}, n_photon::Int, Gr_F_sys::Graphene_Floquet_system)

    tAB = Hopping_G.tAB
    R = Hopping_G.R
    Lambda = Gr_F_sys.Lambda

    H = zeros(ComplexF64, 2, 2)

    for iR in 1:size(R)[1]

        z, theta = Bessel_norm_angle(Lambda, R[iR])
        J_n_z = besselj(n_photon, z)
        phase_AB = dot(k_array, R[iR]) + n_photon * theta
        phase_BA = -dot(k_array, R[iR]) + n_photon * (theta + pi)

        H[1, 2] += tAB * cis(phase_AB) * J_n_z #* A -> B
        H[2, 1] += tAB * cis(phase_BA) * J_n_z #* B -> A

    end

    return H
    
end

#! Need to be checked: Derivative along kx not applied
function Graphene_Lattice_x(k_array::Vector{Float64}, n_photon::Int, Gr_F_sys::Graphene_Floquet_system)

    tAB = Hopping_G.tAB
    R = Hopping_G.R
    Lambda = Gr_F_sys.Lambda

    H_x = zeros(ComplexF64, 2, 2)

    for iR in 1:size(R)[1]

        z, theta = Bessel_norm_angle(Lambda, R[iR])
        J_n_z = besselj(n_photon, z)
        phase_AB = dot(k_array, R[iR]) + n_photon * theta
        phase_BA = -dot(k_array, R[iR]) + n_photon * (theta + pi)

        H_x[1, 2] += tAB * (1im * R[iR][1]) * cis(phase_AB) * J_n_z #* A -> B
        H_x[2, 1] += tAB * (-1im * R[iR][1]) * cis(phase_BA) * J_n_z #* B -> A

    end

    return H_x
    
end

function Graphene_Lattice_y(k_array::Vector{Float64}, n_photon::Int, Gr_F_sys::Graphene_Floquet_system)

    tAB = Hopping_G.tAB
    R = Hopping_G.R
    Lambda = Gr_F_sys.Lambda

    H_y = zeros(ComplexF64, 2, 2)

    for iR in 1:size(R)[1]

        z, theta = Bessel_norm_angle(Lambda, R[iR])
        J_n_z = besselj(n_photon, z)
        phase_AB = dot(k_array, R[iR]) + n_photon * theta
        phase_BA = -dot(k_array, R[iR]) + n_photon * (theta + pi)

        H_y[1, 2] += tAB * (1im * R[iR][2]) * cis(phase_AB) * J_n_z #* A -> B
        H_y[2, 1] += tAB * (-1im * R[iR][2]) * cis(phase_BA) * J_n_z #* B -> A

    end

    return H_y
    
end

function Graphene_Continuum(k_array::Vector{Float64}, n_photon::Int, Gr_F_sys::Graphene_Floquet_system)
    
    hvF = Hopping_G.hvF
    tau_z = Gr_F_sys.tau_z
    Lambda = Gr_F_sys.Lambda

    H = zeros(ComplexF64, 2, 2)

    if n_photon == 0 
        H[1, 2] = hvF * (tau_z * k_array[1] - 1im * k_array[2])
        H[2, 1] = hvF * (tau_z * k_array[1] + 1im * k_array[2])
    elseif n_photon == 1
        if tau_z == 1
            H[1, 2] = hvF * Lambda
        else
            H[2, 1] = hvF * Lambda
        end
    end

    return H

end

function Graphene_Continuum_x(k_array::Vector{Float64}, n_photon::Int, Gr_F_sys::Graphene_Floquet_system)

    hvF = Hopping_G.hvF
    tau_z = Gr_F_sys.tau_z
    Lambda = Gr_F_sys.Lambda

    H_x = zeros(ComplexF64, 2, 2)

    if n_photon == 0 
        H_x[1, 2] = hvF * (tau_z)
        H_x[2, 1] = hvF * (tau_z)
    # elseif n_photon == 1
        # H_x[1, 2] = hvF * Lambda
    end

    return H_x
    
end

function Graphene_Continuum_y(k_array::Vector{Float64}, n_photon::Int, Gr_F_sys::Graphene_Floquet_system)
    
    hvF = Hopping_G.hvF
    tau_z = Gr_F_sys.tau_z
    Lambda = Gr_F_sys.Lambda

    H_y = zeros(ComplexF64, 2, 2)

    if n_photon == 0 
        H_y[1, 2] = hvF * (-1im)
        H_y[2, 1] = hvF * (1im)
    # elseif n_photon == 1
    #     H[1, 2] = hvF * Lambda
    end

    return H_y

end

function Floquet_H(Gr_H::Function, k_array::Vector{Float64}, Gr_F_sys::Graphene_Floquet_system)

    Omega = Gr_F_sys.Omega
    N_Floquet = Gr_F_sys.N_Floquet
    Lambda = Gr_F_sys.Lambda
    H_F_size = Gr_F_sys.H_F_size
    H_ranges = Gr_F_sys.H_ranges

    H_Floquet = zeros(ComplexF64, H_F_size, H_F_size)
    H_T_cache = Dict{Int, Matrix{ComplexF64}}()

    for i in 0:1:(2N_Floquet) # photon number
        H_T_cache[i] = Gr_H(k_array, i, Gr_F_sys)
    end

    for j in 1:(2N_Floquet)
        H_T = H_T_cache[j]
        for i in (j+1):(2N_Floquet+1)
            H_Floquet[H_ranges[i], H_ranges[i-j]] = H_T # H(j)
            H_Floquet[H_ranges[i-j], H_ranges[i]] = H_T' # H(-j)
        end
    end

    for i in 1:(2N_Floquet+1)
        photon_term = (N_Floquet + 1 - i) * Omega * I(2)
        H_Floquet[H_ranges[i], H_ranges[i]] = H_T_cache[0] + photon_term
    end

    return Hermitian(H_Floquet)

end