type adf_result = {
  t_stat : float;
  crit_1pct : float;
  crit_5pct : float;
  crit_10pct : float;
  stationary_5pct : bool;
}

type johansen_result = {
  eigenvalues : float array;
  trace_stats : float array;
  trace_crit_5pct : float array;
  max_eig_stats : float array;
  max_eig_crit_5pct : float array;
  cointegrating_vectors : float array array;
  normalized_weights : float array;
}

type engle_granger_result = {
  hedge_ratio : float;
  intercept : float;
  spread : float array;
  adf : adf_result;
}

val adf_test : ?lags:int -> ?n_vars:int -> float array -> (adf_result, string) result
val engle_granger : ?lags:int -> float array -> float array -> (engle_granger_result, string) result
val johansen : ?lags:int -> float array array -> (johansen_result, string) result
val fit_ou_mle : dt:float -> float array -> (Types.ou_params * float, string) result
