using HCubature
using LinearAlgebra

function occupation_n_array(k_array::Vector{Float64}, n_Osc::Int)

    F_center = Int((size(interpol_data_rho, 2) + 1) / 2)

    return multilinear_interpolation([interpol_k], interpol_data_rho[:, [-n_Osc, n_Osc] .+ F_center, :], [norm(k_array) * Hopping_G.hvF], 1, 2)

end

function up_shift_Floquet_matrix(Gr_F::Matrix{ComplexF64}, H_F_size::Int, H_ranges::Vector{UnitRange{Int64}}, N_Floquet::Int)

    Gr_F_shifted = zeros(ComplexF64, H_F_size, H_F_size)

    for i in 1:(2N_Floquet)
        for j in 1:(2N_Floquet + 1)
            Gr_F_shifted[H_ranges[i], H_ranges[j]] = Gr_F[H_ranges[i+1], H_ranges[j]]
        end
    end

    for j in 2:(2N_Floquet + 1)
        Gr_F_shifted[H_ranges[end], H_ranges[j]] = Gr_F[H_ranges[end], H_ranges[j-1]]
    end

    return Gr_F_shifted

end

function velocity_a_generator(Gr_H_a::Function, k_array::Vector{Float64}, Gr_F_sys::Graphene_Floquet_system)

    N_Floquet = Gr_F_sys.N_Floquet
    V_size, V_F_size, H_ranges = Gr_H_a(Gr_F_sys)

    V_Floquet = zeros(ComplexF64, V_F_size, V_F_size)

    V_T_cache = Dict{Int, Matrix{ComplexF64}}()
    V_Floquet_op_array = zeros(ComplexF64, N_Floquet + 1, V_F_size, V_F_size)

    for i in 0:1:(2N_Floquet)
        V_T_cache[i] = Gr_H_a(k_array, i, Gr_F_sys)
    end

    for i in 1:(2N_Floquet)
        V_T = V_T_cache[i]
        V_T_t = V_T'
        for j in (i+1):(2N_Floquet+1)
            V_Floquet[H_ranges[j], H_ranges[j-i]] = V_T
            V_Floquet[H_ranges[j-i], H_ranges[j]] = V_T_t
        end
    end

    for i in 1:(2N_Floquet + 1)
        V_Floquet[H_ranges[i], H_ranges[i]] = V_T_cache[0]
    end

    V_Floquet_op_array[1, :, :] = V_Floquet

    for i in 2:(N_Floquet + 1)
        V_F_op = V_Floquet_op_array[i-1, :, :]
        V_Floquet_op_array[i, :, :] = up_shift_Floquet_matrix(V_F_op, V_F_size, H_ranges, N_Floquet)
    end

    return V_Floquet_op_array

end

function xy_conductivity_comp(  # Interband Conductivity
    Vx::AbstractMatrix{ComplexF64}, Vy::AbstractMatrix{ComplexF64},
    omega_1::Float64, j1::Int, j2::Int, Omega::Float64,
    E1::Float64, E2::Float64, V1::Vector{ComplexF64}, V2::Vector{ComplexF64}
)

    velocity_x = V1' * Vx * V2
    velocity_y = V2' * Vy * V1

    resonance = (E1 - E2 + j1 * Omega) * (E1 - E2 - (omega_1 + 1e-4im) + j2 * Omega)

    return velocity_x * velocity_y / resonance

end

function xy_conductivity_integrand( # Interband Conductivity
    Gr_H::Function, Gr_H_x::Function, Gr_H_y::Function, k_array::Vector{Float64}, n_Osc::Int, Gr_F_sys::Graphene_Floquet_system,
    mu::Float64, T::Float64, omega_1::Float64
)

    N_Floquet = Gr_F_sys.N_Floquet
    Omega = Gr_F_sys.Omega
    H_ranges = Gr_F_sys.H_ranges
    
    H_size = 2

    evals, evecs = eigen(Floquet_H(Gr_H, k_array, Gr_F_sys))
    velocity_x_array = velocity_a_generator(Gr_H_x, k_array, Gr_F_sys)
    velocity_y_array = velocity_a_generator(Gr_H_y, k_array, Gr_F_sys)

    f_n_array = occupation_n_array(k_array, n_Osc) # index 1 : (-n) and (n) / index 2 : band index

    xy_conductivity_val = 0.0im

    for j in 0:1:(N_Floquet - n_Osc)
        Vx_j = velocity_x_array[(j) + 1, :, :]
        Vx_jn = velocity_x_array[(j + n_Osc) + 1, :, :]
        Vy_j = velocity_y_array[(j) + 1, :, :]
        Vy_jn = velocity_y_array[(j + n_Osc) + 1, :, :]

        for i in 1:1:H_size
            for k in 1:1:H_size
                if k == i; continue; end

                xy_conductivity_val_1 = 0.0im # f^(-n) term
                xy_conductivity_val_2 = 0.0im # f^(n) term

                E_alpha = evals[H_ranges[N_Floquet+1][i]]
                V_alpha = evecs[:, H_ranges[N_Floquet+1][i]]

                E_beta = evals[H_ranges[N_Floquet+1][k]]
                V_beta = evecs[:, H_ranges[N_Floquet+1][k]]

                f_ab_n = f_n_array[:, i] - f_n_array[:, k] # f_alpha^(n) - f_beta^(n)

                if n_Osc == 0
                    if j == 0
                        xy_conductivity_val_1 += xy_conductivity_comp(Vx_j, Vy_j, omega_1, j, j, Omega, E_alpha, E_beta, V_alpha, V_beta) # f^(0) * V_x^(0) V_y^(0)
                    else
                        xy_conductivity_val_1 += xy_conductivity_comp(Vx_j', Vy_j, omega_1, j, j, Omega, E_alpha, E_beta, V_alpha, V_beta) # f^(0) * V_x^(-j) V_y^(j)
                        xy_conductivity_val_1 += xy_conductivity_comp(Vx_j, Vy_j', omega_1, -j, -j, Omega, E_alpha, E_beta, V_alpha, V_beta) # f^(0) * V_x^(j) V_y^(-j)
                    end

                else
                    xy_conductivity_val_1 += xy_conductivity_comp(Vx_j', Vy_jn, omega_1, j, j+n_Osc, Omega, E_alpha, E_beta, V_alpha, V_beta) # f^(-n) * V_x^(-j) V_y^(j+n)
                    xy_conductivity_val_1 += xy_conductivity_comp(Vx_jn, Vy_j', omega_1, -j-n_Osc, -j, Omega, E_alpha, E_beta, V_alpha, V_beta) # f^(-n) * V_x^(j+n) V_y^(-j)
                    xy_conductivity_val_2 += xy_conductivity_comp(Vx_jn', Vy_j, omega_1, j+n_Osc, j, Omega, E_alpha, E_beta, V_alpha, V_beta) # f^(n) * V_x^(-j-n) V_y^(j)
                    xy_conductivity_val_2 += xy_conductivity_comp(Vx_j, Vy_jn', omega_1, -j, -j-n_Osc, Omega, E_alpha, E_beta, V_alpha, V_beta) # f^(n) * V_x^(j) V_y^(-j-n)
                end

                xy_conductivity_val += f_ab_n[1] * xy_conductivity_val_1 + f_ab_n[2] * xy_conductivity_val_2

            end
        end

    end

    xy_conductivity_val = 1im * xy_conductivity_val

    return [real(xy_conductivity_val), imag(xy_conductivity_val)]

end

function xy_conductivity_isotropic(   # Interband Conductivity
    Gr_H::Function, Gr_H_x::Function, Gr_H_y::Function,
    k_limit::Vector{Float64}, n_Osc::Int, Gr_F_sys::Graphene_Floquet_system,
    mu::Float64, T::Float64, omega_1::Float64, eta::Float64;
    rtol_setting::Float64=1e-6, atol_setting::Float64=1e-6, max_iter_setting::Int=Int(1e+6)
)

    kmin, kmax = k_limit

    result, err = hcubature(
        (x) -> 2pi * x[1] * xy_conductivity_integrand(
            Gr_H, Gr_H_x, Gr_H_y, x[1] * [1., 0.], n_Osc, Gr_F_sys,
            mu, T, omega_1
        ),
        [kmin], [kmax];
        rtol=rtol_setting, atol=atol_setting, maxevals=max_iter_setting
    )

    return result / (2pi), err / (2pi) # e^2/h

end

function multilinear_interpolation(x, y, x_new, param_dim::Int, data_dim::Int)

    # 차원 체크
    if length(x) != param_dim
        error("Dimension error: x의 길이가 입력된 차원 param_dim과 일치하지 않음!")
    elseif length(x_new) != param_dim
        error("Dimension error: x_new의 길이가 입력된 차원 param_dim과 일치하지 않음!")
    elseif length(size(y)) - param_dim != data_dim
        error("Dimension error: y의 차원이 입력된 차원 data_dim과 일치하지 않음!")
    end

    # 크기 체크
    for i in 1:param_dim
        if length(x[i]) != size(y, i)
            error("Size error: $(i)번째 parameter의 크기가 y의 $(i)번째 크기와 일치하지 않음!")
        end
    end

    # 메타데이터
    y_eltype = eltype(y)
    data_size = size(y)[(param_dim + 1):end]
    colons = ntuple(i -> Colon(), data_dim)

    # 보간 구간 찾기
    idx = zeros(Int, param_dim)
    for i in 1:param_dim
        found = findlast(x[i] .<= x_new[i])
        if found === nothing || x_new[i] > x[i][end]
            error("Interpolation error: x_new[$i] 값이 x[$i] 범위를 벗어남!")
        end
        idx[i] = found
        # x_new[i] = x[i][end]이면 구간 한 단계 낮춤
        if idx[i] == length(x[i])
            idx[i] = idx[i] - 1
        end
    end

    # N-선형 보간 공식 적용 (N = param_dim)
    x_start = [x[i][idx[i]] for i in 1:param_dim]
    x_end = [x[i][idx[i] + 1] for i in 1:param_dim]
    y_bound = zeros(y_eltype, ntuple(i -> 2, param_dim)..., data_size...)
    for j in Iterators.product([1:2 for i in 1:1:param_dim]...) # n-dimensional 보간 구간의 모든 점에서의 input data
        y_bound[j..., colons...] = y[(idx + collect(j) .- 1)..., colons...] # e.g. y_bound[1, 2, 1, :,...] = y[idx[1], idx[2] + 1, idx[3], :,...]
    end

    y_interpol = y_bound
    for i in 0:1:(param_dim - 1)
        dim = param_dim - i
        y_cache = zeros(y_eltype, ntuple(i -> 2, (dim - 1))..., data_size...)
        for j in Iterators.product([1:2 for i in 1:(dim - 1)]...)
            y_cache[j..., colons...] .= y_interpol[j..., 1, colons...] + (y_interpol[j..., 2, colons...] - y_interpol[j..., 1, colons...]) * (x_new[dim] - x_start[dim]) / (x_end[dim] - x_start[dim])
        end
        y_interpol = y_cache
    end

    return y_interpol

end