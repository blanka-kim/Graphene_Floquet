using LinearAlgebra

include("Graphene_Hamiltonian.jl")

function Bloch_theta_phi(Gr_H::Function, k_array::Vector{Float64}, Gr_F_sys::Graphene_Floquet_system; eta::Float64=0.0)

    if Gr_H(Gr_F_sys)[1] != 2
        error("H_size does not equal 2!")
    end

    a = real.(Pauli_M2V(Gr_H(k_array, 0, Gr_F_sys; Peierls=false))) + [0, 0, eta]
    theta = angle(a[3] + 1im * sqrt(a[1]^2 + a[2]^2))
    phi = angle(a[1] + 1im * a[2])

    return theta, phi
    
end

function angle_compensation(a::Float64)
    if a < 0
        return a + 2pi
    else
        return a
    end
end