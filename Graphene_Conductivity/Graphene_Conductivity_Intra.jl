using HCubature
using LinearAlgebra

function d_occupation_n_array(k_array::Vector{Float64}, n_Osc::Int)

    F_center = Int((size(interpol_data_rho, 2) + 1) / 2)

    return Quadratic_Interpol_Derivative(interpol_k, interpol_data_rho[:, [-n_Osc, n_Osc] .+ F_center, :], norm(k_array) * Hopping_G.hvF, 2)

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
    Lambda = Gr_F_sys.Lambda
    V_F_size = Gr_F_sys.H_F_size
    H_ranges = Gr_F_sys.H_ranges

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

function xy_conductivity_comp(    # Intraband Conductivity
    Vy::AbstractMatrix{ComplexF64}, Va::Vector{ComplexF64},
    omega_1::Float64, eta::Float64, j::Int, Omega::Float64
)

    velocity_y = Va' * Vy * Va

    resonance = (omega_1 + 1im * eta) + j * Omega

    return velocity_y / resonance

end

function xy_conductivity_integrand( # Intraband Conductivity
    Gr_H::Function, Gr_H_x::Function, Gr_H_y::Function, k_array::Vector{Float64}, n_Osc::Int, Gr_F_sys::Graphene_Floquet_system,
    mu::Float64, T::Float64, omega_1::Float64, eta::Float64
)

    N_Floquet = Gr_F_sys.N_Floquet
    Omega = Gr_F_sys.Omega
    H_ranges = Gr_F_sys.H_ranges
    H_size = 2

    evals, evecs = eigen(Floquet_H(Gr_H, k_array, Gr_F_sys))
    # velocity_x_array = velocity_a_generator(Gr_H_x, k_array, Gr_F_sys)
    # velocity_y_array = velocity_a_generator(Gr_H_y, k_array, Gr_F_sys)
    Vy_n = velocity_a_generator(Gr_H_y, k_array, Gr_F_sys)[n_Osc + 1, :, :]

    dfdk_n_array = d_occupation_n_array(k_array, n_Osc) # index 1 : (-n) and (n) / index 2 : band index

    xy_conductivity_val = 0.0im

    for i in 1:1:H_size

        E_alpha = evals[H_ranges[N_Floquet+1][i]]
        V_alpha = evecs[:, H_ranges[N_Floquet+1][i]]

        if n_Osc == 0
            xy_conductivity_val += dfdk_n_array[1, i] * xy_conductivity_comp(Vy_n, V_alpha, omega_1, eta, 0, Omega) # df/dk^(0) * V_y^(0)
        else
            xy_conductivity_val += dfdk_n_array[1, i] * xy_conductivity_comp(Vy_n, V_alpha, omega_1, eta, -n_Osc, Omega) # df/dk^(-n) * V_y^(n)
            xy_conductivity_val += dfdk_n_array[2, i] * xy_conductivity_comp(Vy_n', V_alpha, omega_1, eta, n_Osc, Omega) # df/dk^(n) * V_y^(-n)
        end

    end

    xy_conductivity_val = 1im * xy_conductivity_val

    return [real(xy_conductivity_val), imag(xy_conductivity_val)]

end

function xy_conductivity_isotropic( # Intraband Conductivity
    Gr_H::Function, Gr_H_x::Function, Gr_H_y::Function,
    k_limit::Vector{Float64}, n_Osc::Int, Gr_F_sys::Graphene_Floquet_system,
    mu::Float64, T::Float64, omega_1::Float64, eta::Float64;
    rtol_setting::Float64=1e-6, atol_setting::Float64=1e-6, max_iter_setting::Int=Int(1e+6)
)

    kmin, kmax = k_limit

    result, err = hcubature(
        (x) -> 2pi * x[1] * xy_conductivity_integrand(
            Gr_H, Gr_H_x, Gr_H_y, x[1] * [1., 0.], n_Osc, Gr_F_sys,
            mu, T, omega_1, eta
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
            error("Size error: $(i)번째 parameter의 크기가 y의 $(i)번째 크기와 일치하지 않음")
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
            error("Interpolation error: x_new[$i] 값이 x[$i] 범위를 벗어남")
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

function Linear_Interpolation(x, y, x_new)
    idx = findlast(x .<= x_new)  # x_new에 해당하는 구간 찾기
    if idx === nothing || idx == length(x)
        error("x_new 값이 범위를 벗어남")
    end
    # 선형 보간 공식 적용
    x1, x2 = x[idx], x[idx+1]
    y1, y2 = y[idx, :], y[idx+1, :]
    return y1 + (y2 - y1) * (x_new - x1) / (x2 - x1)
end

function Quadratic_Interpolation_coefficients(x, y, x_new, data_dim::Int)

    # 차원 체크
    if length(size(y)) - 1 != data_dim
        error("Dimension error: y의 차원이 입력된 차원 data_dim과 일치하지 않음!")
    end

    # 크기 체크
    if length(x) != size(y, 1)
        error("Size error: x의 크기가 y의 parameter 차원의 크기와 일치하지 않음!")
    end

    # 메타데이터
    y_eltype = eltype(y)
    data_size = size(y)[2:end]
    colons = ntuple(i -> Colon(), data_dim)

    # 보간 구간 찾기
    idx = findlast(x .<= x_new) 
    if idx === nothing || x_new > x[end]
        error("Value error: x_new 값이 범위를 벗어남!")
    end
    # x_new = x[1]이면 구간 한 단계 높임
    if idx == 1; idx = idx + 1; end
    # x_new = x[end]이면 구간 한 단계 낮춤
    if idx == length(x); idx = idx - 1; end

    # 이차 보간 공식 적용
    x_cache = x[idx .+ [-1, 0, 1]]
    y_cache = y[idx .+ [-1, 0, 1], colons...]
    if x_cache[1] == x_cache[2] || x_cache[2] == x_cache[3]
        error("Interpolation error: x1, x2, x3 중 두 값이 같음!")
    end
    y_reshape = reshape(y_cache, 3, :)
    coeffs_cache = inv([x_cache[1]^2 x_cache[1] 1; x_cache[2]^2 x_cache[2] 1; x_cache[3]^2 x_cache[3] 1]) * y_reshape
    coeffs = reshape(coeffs_cache, size(y_cache)) # 원래 차원으로 복원
    
    return coeffs[1, colons...], coeffs[2, colons...], coeffs[3, colons...]

end

function Quadratic_Interpolation(x, y, x_new, data_dim::Int)

    a, b, c = Quadratic_Interpolation_coefficients(x, y, x_new, data_dim)

    return a * x_new^2 + b * x_new + c

end

function Quadratic_Interpol_Derivative(x, y, x_new, data_dim::Int; interpol_coeff::Function = Quadratic_Interpolation_coefficients)

    a, b, c = interpol_coeff(x, y, x_new, data_dim)

    return 2a * x_new + b

end