type strategy =
  | Leung_li_gated
  | Leung_li_unfiltered
  | Z_score_band

val simulate_ou_path :
  seed:int -> n:int -> ou:Types.ou_params -> break_at:int option ->
  drift_shock:float -> vol_mult:float -> float array

val run_walk_forward :
  config:Types.execution_config -> strategy:strategy -> spread:float array ->
  (Types.backtest_result, string) result
