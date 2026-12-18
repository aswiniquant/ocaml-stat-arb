val eval_f : ou:Types.ou_params -> r:float -> x:float -> float
val eval_f_prime : ou:Types.ou_params -> r:float -> x:float -> float
val eval_g : ou:Types.ou_params -> r:float -> x:float -> float
val eval_g_prime : ou:Types.ou_params -> r:float -> x:float -> float
val exit_residual : ou:Types.ou_params -> r:float -> c:float -> b:float -> float
val entry_residual : ou:Types.ou_params -> r:float -> c:float -> d:float -> float
val entry_residual_with_b :
  ou:Types.ou_params -> r:float -> c:float -> b_star:float -> d:float -> float
val solve_boundaries :
  ou:Types.ou_params -> r:float -> c:float -> (Types.stopping_bounds, string) result
