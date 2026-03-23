using HCubature
using LinearAlgebra

function velocity_a(Gr_H_a::Function, k_array::Vector{Float64}, Gr_F_sys::Graphene_Floquet_system)

    N_Floquet = Gr_F_sys.N_Floquet
    V_size, V_F_size, H_ranges = Gr_H_a(Gr_F_sys)

    V_Floquet = zeros(ComplexF64, V_F_size, V_F_size)
    V_T_cache = Dict{Int, Matrix{ComplexF64}}()

    for i in 0:1:(2N_Floquet)
        V_T_cache[i] = Gr_H_a(k_array, i, Gr_F_sys)
    end

    for i in 0:1:(2N_Floquet)
        V_T = V_T_cache[i]
        V_T_t = V_T'
        for j in (i+1):(2N_Floquet+1)
            V_Floquet[H_ranges[j], H_ranges[j-i]] = V_T
            V_Floquet[H_ranges[j-i], H_ranges[j]] = V_T_t
        end
    end

    for i in 1:(2N_Floquet+1)
        V_Floquet[H_ranges[i], H_ranges[i]] = V_T_cache[0]
    end

    return V_Floquet
    
end

function Berry_curvature_comp(
    Vx::AbstractMatrix{<:ComplexF64}, Vy::AbstractMatrix{<:ComplexF64},
    E1::Float64, E2::Float64, V1::Vector{ComplexF64}, V2::Vector{ComplexF64}
)
    velocity_x = V1' * Vx * V2
    velocity_y = V2' * Vy * V1
    resonance = (E1 - E2)^2

    return imag(velocity_x * velocity_y / resonance)
end

function Berry_curvature(Gr_H::Function, Gr_H_x::Function, Gr_H_y::Function, k_array::Vector{Float64}, Gr_F_sys::Graphene_Floquet_system, band_ind::Int)

    N_Floquet = Gr_F_sys.N_Floquet
    Omega = Gr_F_sys.Omega
    H_size, H_F_size, H_ranges = Gr_H(Gr_F_sys)
    # H_ranges = Gr_F_sys.H_ranges # [(2i-1):(2i) for i in 1:(2N_Floquet + 1)]
    # H_F_size = Gr_F_sys.H_F_size # 2 * (2N_Floquet + 1)
    # H_size = Gr_F_sys.H_size
    if band_ind > H_size || band_ind < 1
        error("Error: band index input is not in 1:H_size!")
    end

    evals, evecs = eigen(Floquet_H(Gr_H, k_array, Gr_F_sys))
    Vx = velocity_a(Gr_H_x, k_array, Gr_F_sys)
    Vy = velocity_a(Gr_H_y, k_array, Gr_F_sys)

    Berry_curv_val = 0.0
    E_alpha = evals[H_ranges[N_Floquet+1][band_ind]] # zero photon
    V_alpha = evecs[:, H_ranges[N_Floquet+1][band_ind]]


    for i in 1:H_F_size
        if i != H_ranges[N_Floquet+1][band_ind]
            E_beta = evals[i]
            V_beta = evecs[:, i]
            Berry_curv_val += Berry_curvature_comp(Vx, Vy, E_alpha, E_beta, V_alpha, V_beta)
        end
    end

    return Berry_curv_val * (-2) # -2imag (~~)

end

function Chern_number_helical(
    Gr_H::Function, Gr_H_x::Function, Gr_H_y::Function,
    kx_limit::Vector{Float64}, phi_limit::Vector{Float64}, ky_kx::Float64,
    Gr_F_sys::Graphene_Floquet_system, band_ind::Int;
    kcenter::Vector{Float64}=[0., 0.],
    rtol::Float64=1e-6, atol::Float64=1e-6, maxevals::Int=Int(1e+6)
)

    kx_min, kx_max = kx_limit
    phi_min, phi_max = phi_limit

    res, err = hcubature(
        (x) -> ky_kx * x[1] * Berry_curvature(
            Gr_H, Gr_H_x, Gr_H_y,
            x[1] * [cos(x[2]), ky_kx * sin(x[2])] .+ kcenter,
            Gr_F_sys, band_ind
        ),
        [kx_min, phi_min],
        [kx_max, phi_max];
        rtol=rtol,
        atol=atol,
        maxevals=maxevals
    )

    return [res, err] / (2pi)

end