using LinearAlgebra
using QuantumOptics
using HCubature


function HJJ_Graphene_0(t, rho, k_array::Vector{Float64}, Gr_F_sys::Graphene_Floquet_system)

    Ht = Operator(basis_Gr, Graphene_Continuum_t(t, k_array, Gr_F_sys))
    # Ev, Ec = eigenenergies(Ht)
    # vt, ct = eigenstates(Ht)[2]

    J0 = Operator(basis_Gr, zeros(ComplexF64, 2, 2))

    return Ht * Hopping_G.eV_to_inv_fs, [J0], [dagger(J0)]
    
end

function HJJ_Graphene(t, rho, k_array::Vector{Float64}, Gr_F_sys::Graphene_Floquet_system)

    mu, T = Gr_F_sys.mu, Gr_F_sys.T
    T1, T2 = Gr_F_sys.T1, Gr_F_sys.T2
    
    Ht = Operator(basis_Gr, Graphene_Continuum_t(t, k_array, Gr_F_sys))
    Ev, Ec = eigenenergies(Ht)
    vt, ct = eigenstates(Ht)[2]

    c5 = Fermi_Dirac_dist(Ec - Ev, mu, T) / T1
    c6 = 1 / T1 - c5
    # c6 = Fermi_Dirac_dist(Ev - Ec, mu, T) / T1
    γz = 1 / (2T2) - 1 / (4T1)

    J5 = sqrt(c5) * ct ⊗ dagger(vt)
    J6 = sqrt(c6) * vt ⊗ dagger(ct)
    J11 = sqrt(γz) * (ct ⊗ dagger(ct) - vt ⊗ dagger(vt))

    return Ht * Hopping_G.eV_to_inv_fs, [J5, J6, J11], [dagger(J5), dagger(J6), dagger(J11)]
    
end

function initial_density(k_array::Vector{Float64})

    eig_vc0 = eigenstates(Operator(basis_Gr, Graphene_Continuum_0(k_array, tau_z)))
    Ev, Ec = eig_vc0[1]
    v0, c0 = eig_vc0[2]

    return Fermi_Dirac_dist(Ev, mu, T) * v0 ⊗ dagger(v0) + Fermi_Dirac_dist(Ec, mu, T) * c0 ⊗ dagger(c0)
    
end

function state_time_evolution(
    tspan::Vector{Float64}, k_array::Vector{Float64}, Gr_F_sys::Graphene_Floquet_system;
    rtol_setting::Float64 = 1e-10, atol_setting::Float64 = 1e-10
)

    Ht(t, psi) = Operator(basis_Gr, Graphene_Continuum_t(t, k_array, Gr_F_sys) * Hopping_G.eV_to_inv_fs) # unit of fs⁻¹

    tout, At_out = timeevolution.schroedinger_dynamic(tspan, state_A, Ht; reltol=rtol_setting, abstol=atol_setting)
    tout, Bt_out = timeevolution.schroedinger_dynamic(tspan, state_B, Ht; reltol=rtol_setting, abstol=atol_setting)

    return tout[2:end], At_out[2:end], Bt_out[2:end]
    
end

function density_master_time_evolution(
    rho_init, tspan::Vector{Float64}, k_array::Vector{Float64}, Gr_F_sys::Graphene_Floquet_system;
    rtol_setting::Float64 = 1e-10, atol_setting::Float64 = 1e-10
)

    HJJ(t, rho) = HJJ_Graphene(t, rho, k_array, Gr_F_sys) # unit of fs⁻¹

    tout, rho_t = timeevolution.master_dynamic(tspan, rho_init, HJJ; reltol=rtol_setting, abstol=atol_setting)

    return tout[2:end], rho_t[2:end]

end

function state_time_evolution(t_init::Float64, t_range::Vector{Float64}, k_array::Vector{Float64}, Gr_F_sys::Graphene_Floquet_system; rtol_setting::Float64 = 1e-10, atol_setting::Float64 = 1e-10)
    return state_time_evolution(vcat([t_init], t_range), k_array, Gr_F_sys; rtol_setting=rtol_setting, atol_setting=atol_setting)
end

function density_master_time_evolution(rho_init, t_init::Float64, t_range::Vector{Float64}, k_array::Vector{Float64}, Gr_F_sys::Graphene_Floquet_system; rtol_setting::Float64 = 1e-10, atol_setting::Float64 = 1e-10)
    return density_master_time_evolution(rho_init, vcat([t_init], t_range), k_array, Gr_F_sys; rtol_setting=rtol_setting, atol_setting=atol_setting)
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

#* U†HU = H_diag
function Ekt_and_Ukt(t::Float64, k_array::Vector, Gr_F_sys::Graphene_Floquet_system)

    eig_sys = eigen(Graphene_Continuum_t(t, k_array, Gr_F_sys))
    Ekt = eig_sys.values
    Ukt = eig_sys.vectors

    return Ekt, Ukt

end