
begin="julia -t 32 Occupation_F.jl"
model="Graphene"
data="rho_F"

#       model  |  cyc_init cycle_num step_per_cyc | Osc_cutoff | k_start k_end k_num | phi_start phi_end phi_num | num_proc | datatype

$begin  $model        0        20        200             2          0.0   0.2   200         0.       0.      1        12       $data