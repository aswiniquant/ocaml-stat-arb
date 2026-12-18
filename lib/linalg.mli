type eig_sym = {
  values : float array;
  vectors : float array array;
}

val mean : float array -> float
val variance : float array -> float
val covariance : float array -> float array -> float
val dot : float array -> float array -> float
val mat_transpose : float array array -> float array array
val mat_mul : float array array -> float array array -> float array array
val mat_vec : float array array -> float array -> float array
val mat_inv_spd : ?jitter:float -> float array array -> (float array array, string) result
val cholesky : ?jitter:float -> float array array -> (float array array, string) result
val jacobi_eigen : ?max_iter:int -> ?tol:float -> float array array -> (eig_sym, string) result
val ols : ?ridge:float -> float array array -> float array -> (float array, string) result
val generalized_eigen_sym :
  ?jitter:float -> float array array -> float array array -> (eig_sym, string) result
