
begin="julia -t 32 Occupation_F.jl"
model="Graphene"
data="rho_F"

#       model  |  t_init cycle_num step_per_cyc | Osc_cutoff | k_start k_end k_num | phi_start phi_end phi_num | num_proc | datatype

$begin  $model       0.      10        200            2          0.0   0.4   1000         0.       0.      1        14      $data