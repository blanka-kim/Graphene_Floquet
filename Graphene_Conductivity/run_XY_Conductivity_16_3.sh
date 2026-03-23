
begin="julia -t 32 XY_Conductivity.jl"
model="Graphene"
data="XY_inter"

#       model   datatype  | Osc_cutoff | k_start k_end k_num | omega_1 inv_eta | num_proc

$begin  $model   $data          2         1.45   1.55  500      0.0    50.0       16