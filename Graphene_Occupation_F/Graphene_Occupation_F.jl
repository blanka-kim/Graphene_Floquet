using LinearAlgebra
using HCubature

function Occupation_Floquet_integrand(k::Float64, i_Floquet::Int, t::Float64, interpol_t::Vector{Float64}, interpol_data_rho_F::Array{ComplexF64})

    # T_omega = Omega_to_period(omega)

    Oscillation_factor = exp(1im * i_Floquet * (2pi/Gr_F_sys.T_period) * t)
    
    rho_F = multilinear_interpolation([interpol_t], interpol_data_rho_F, [t], 1, 2)

    return Oscillation_factor * [rho_F[1, 1], rho_F[2, 2]]
    
end

function Occupation_Floquet(
    k::Float64, i_Floquet::Int, t_limit::Vector{Float64}, interpol_t::Vector{Float64}, interpol_data_rho_F::Array{ComplexF64};
    rtol_setting::Float64 = 1e-6, atol_setting::Float64 = 1e-6, max_iter_setting::Int = Int(1e+6)
)

    tmin, tmax = t_limit

    result, err = hcubature(
        x -> Occupation_Floquet_integrand(
            k, i_Floquet, x[1],
            interpol_t, interpol_data_rho_F
        ),
        [tmin],
        [tmax];
        rtol = rtol_setting,
        atol = atol_setting,
        maxevals = max_iter_setting
    )

    return [result, err] / (tmax - tmin)
    
end

function Occupation_k_integrand(
    k::Float64, t1::Float64, t2::Float64,
    # n_Floquet::Int, n_band::Int,
    omega_limit::Vector{Float64},
    Gr_F_sys::Graphene_Floquet_system,
    interpol_data_rho_k::Array{ComplexF64}, interpol_data_Ut_k::Array{ComplexF64}
)

    # Omega_ = 2pi / Omega_to_period(Gr_F_sys.Omega)

    # omega_1 = (n_Floquet + n_band/2 - 1) * Omega_
    # omega_2 = (n_Floquet + n_band/2 - 1/2) * Omega_

    omega_min, omega_max = omega_limit * Hopping_G.eV_to_inv_fs

    if t1 - t2 != 0.0
        Int_dω_Fourier_factor = -1im / (t1 - t2) * (exp(1im * omega_max * (t1 - t2)) - exp(1im * omega_min * (t1 - t2)))
    else
        Int_dω_Fourier_factor = (omega_max - omega_min)
    end
    
    trace_Green = tr(Lesser_Green_function(k, t1, t2, interpol_data_rho_k, interpol_data_Ut_k))

    return imag(Int_dω_Fourier_factor * trace_Green)
    
end

function Occupation_k(
    k::Float64, t_limit::Vector{Float64}, 
    # n_Floquet::Int, n_band::Int,
    omega_limit::Vector{Float64},
    Gr_F_sys::Graphene_Floquet_system, interpol_data_rho_k::Array{ComplexF64}, interpol_data_Ut_k::Array{ComplexF64};
    rtol_setting::Float64 = 1e-6, atol_setting::Float64 = 1e-6, max_iter_setting::Int = Int(1e+6)
)

    tmin, tmax = t_limit

    result, err = hcubature(
        x -> Occupation_k_integrand(
            k, x[1], x[2],
            # n_Floquet, n_band,
            omega_limit,
            Gr_F_sys,
            interpol_data_rho_k, interpol_data_Ut_k
        ),
        [tmin, tmin],
        [tmax, tmax];
        rtol = rtol_setting,
        atol = atol_setting,
        maxevals = max_iter_setting
    )

    return [result, err] / (tmax - tmin)
    
end

function linear_interpolation(x, y, x_new)
    idx = findlast(x .<= x_new)  # x_new에 해당하는 구간 찾기
    if idx === nothing || (idx == length(x) && x_new > x[idx])
        error("x_new 값이 범위를 벗어남")
    end
    # x_new = x[end]이면 한 단계 아래 구간에서 보간
    if x_new == x[end]; idx = idx - 1; end
    # 선형 보간 공식 적용
    x1, x2 = x[idx], x[idx+1]
    y1, y2 = y[idx, :], y[idx+1, :]
    return y1 + (y2 - y1) * (x_new - x1) / (x2 - x1)
end

function bilinear_interpolation(x, y, x_new)

    idx1 = findlast(x[1] .<= x_new[1])
    idx2 = findlast(x[2] .<= x_new[2])
    if idx1 === nothing || (idx1 == length(x[1]) && x_new[1] > x[1][idx])
        error("x_new[1] 값이 x[1] 범위를 벗어남")
    end
    if idx2 === nothing || (idx2 == length(x[2]) && x_new[2] > x[2][idx])
        error("x_new[2] 값이 x[2] 범위를 벗어남")
    end
    
    # x_new[i] = x[i][end]이면 한 단계 아래 구간에서 보간
    if idx1 == length(x[1]); idx1 = idx1 - 1; end
    if idx2 == length(x[2]); idx2 = idx2 - 1; end
    
    # 쌍선형 보간 공식 적용
    x1_low, x1_upp = x[1][idx1], x[1][idx1 + 1]
    x2_low, x2_upp = x[2][idx2], x[2][idx2 + 1]
    y_00, y_10 = y[idx1, idx2, :], y[idx1 + 1, idx2, :]
    y_01, y_11 = y[idx1, idx2 + 1, :], y[idx1 + 1, idx2 + 1, :]
    
    y_0i = y_00 + (y_01 - y_00) * (x_new[2] - x2_low) / (x2_upp - x2_low)
    y_1i = y_10 + (y_11 - y_10) * (x_new[2] - x2_low) / (x2_upp - x2_low)

    return y_0i + (y_1i - y_0i) * (x_new[1] - x1_low) / (x1_upp - x1_low)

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