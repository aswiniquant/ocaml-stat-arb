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

(* MacKinnon (1994/2010) asymptotic Engle-Granger residual critical values (no trend) *)
let mackinnon_crits n_vars =
  match n_vars with
  | 1 -> (-3.43, -2.86, -2.57)
  | 2 -> (-3.90, -3.34, -3.04)
  | 3 -> (-4.29, -3.74, -3.45)
  | _ -> (-4.65, -4.10, -3.81)

(* Osterwald-Lenum (1992) Johansen trace & max-eigenvalue 5% critical values (Case 1/2) *)
let johansen_crits_5pct n =
  let trace =
    match n with
    | 2 -> [| 15.41; 3.76 |]
    | 3 -> [| 29.68; 15.41; 3.76 |]
    | 4 -> [| 47.21; 29.68; 15.41; 3.76 |]
    | _ -> Array.init n (fun k -> 3.76 +. (11.65 *. float_of_int (n - 1 - k)))
  in
  let max_eig =
    match n with
    | 2 -> [| 14.07; 3.76 |]
    | 3 -> [| 20.97; 14.07; 3.76 |]
    | 4 -> [| 27.07; 20.97; 14.07; 3.76 |]
    | _ -> Array.init n (fun k -> 3.76 +. (10.31 *. float_of_int (n - 1 - k)))
  in
  (trace, max_eig)

let adf_test ?(lags = 1) ?(n_vars = 2) x =
  let n = Array.length x in
  let p = max 0 lags in
  if n <= p + 6 then Error "Coint.adf_test: sample too short"
  else
    let m = n - 1 - p in
    let design = Array.make_matrix m (1 + p) 0.0 in
    let y = Array.make m 0.0 in
    for i = 0 to m - 1 do
      let t = i + p in
      y.(i) <- x.(t + 1) -. x.(t);
      design.(i).(0) <- x.(t);
      for k = 1 to p do
        design.(i).(k) <- x.(t + 1 - k) -. x.(t - k)
      done
    done;
    match Linalg.ols ~ridge:1e-10 design y with
    | Error e -> Error e
    | Ok beta ->
        let rss = ref 0.0 in
        for i = 0 to m - 1 do
          let pred = Linalg.dot design.(i) beta in
          let r = y.(i) -. pred in
          rss := !rss +. (r *. r)
        done;
        let dof = float_of_int (max 1 (m - (1 + p))) in
        let s2 = !rss /. dof in
        let xtx = Array.make_matrix (1 + p) (1 + p) 0.0 in
        for i = 0 to m - 1 do
          for j = 0 to p do
            for k = j to p do
              let v = design.(i).(j) *. design.(i).(k) in
              xtx.(j).(k) <- xtx.(j).(k) +. v;
              if j <> k then xtx.(k).(j) <- xtx.(k).(j) +. v
            done
          done
        done;
        for j = 0 to p do xtx.(j).(j) <- xtx.(j).(j) +. 1e-10 done;
        match Linalg.mat_inv_spd ~jitter:1e-12 xtx with
        | Error e -> Error e
        | Ok inv ->
            let se0 = sqrt (max 1e-18 (s2 *. inv.(0).(0))) in
            let t_stat = beta.(0) /. se0 in
            let c1, c5, c10 = mackinnon_crits n_vars in
            Ok {
              t_stat;
              crit_1pct = c1;
              crit_5pct = c5;
              crit_10pct = c10;
              stationary_5pct = (t_stat < c5);
            }

let engle_granger ?(lags = 1) y x =
  let n = min (Array.length y) (Array.length x) in
  if n < 10 then Error "Coint.engle_granger: sample too short"
  else
    let design = Array.init n (fun i -> [| 1.0; x.(i) |]) in
    match Linalg.ols ~ridge:1e-10 design y with
    | Error e -> Error e
    | Ok beta ->
        let intercept = beta.(0) and hedge_ratio = beta.(1) in
        let spread = Array.init n (fun i -> y.(i) -. intercept -. (hedge_ratio *. x.(i))) in
        match adf_test ~lags ~n_vars:2 spread with
        | Error e -> Error e
        | Ok adf -> Ok { hedge_ratio; intercept; spread; adf }

let cross_cov a b =
  let t = Array.length a in
  let n = Array.length a.(0) in
  let m = Array.length b.(0) in
  let ma = Array.init n (fun j -> Linalg.mean (Array.init t (fun i -> a.(i).(j)))) in
  let mb = Array.init m (fun j -> Linalg.mean (Array.init t (fun i -> b.(i).(j)))) in
  let out = Array.make_matrix n m 0.0 in
  for i = 0 to n - 1 do
    for j = 0 to m - 1 do
      let s = ref 0.0 in
      for k = 0 to t - 1 do
        s := !s +. ((a.(k).(i) -. ma.(i)) *. (b.(k).(j) -. mb.(j)))
      done;
      out.(i).(j) <- !s /. float_of_int (max 1 (t - 1))
    done
  done;
  out

let phillips_normalize vec =
  let n = Array.length vec in
  if n = 0 then [||]
  else
    let anchor = vec.(0) in
    let scale =
      if abs_float anchor > 1e-6 then anchor
      else
        let best = ref 0 in
        for i = 1 to n - 1 do
          if abs_float vec.(i) > abs_float vec.(!best) then best := i
        done;
        if abs_float vec.(!best) > 1e-12 then vec.(!best) else 1.0
    in
    Array.map (fun v -> v /. scale) vec

let johansen ?(lags = 1) prices =
  let t = Array.length prices in
  let p = max 1 lags in
  if t <= p + 6 then Error "Coint.johansen: sample too short"
  else
    let n = Array.length prices.(0) in
    if n < 2 then Error "Coint.johansen: need at least 2 assets"
    else
      let m = t - p in
      let dz = Array.make_matrix m n 0.0 in
      let z_lag = Array.make_matrix m n 0.0 in
      for i = 0 to m - 1 do
        let idx = i + p in
        for j = 0 to n - 1 do
          dz.(i).(j) <- prices.(idx).(j) -. prices.(idx - 1).(j);
          z_lag.(i).(j) <- prices.(idx - 1).(j)
        done
      done;
      let s00 = cross_cov dz dz in
      let s11 = cross_cov z_lag z_lag in
      let s01 = cross_cov dz z_lag in
      let s10 = Linalg.mat_transpose s01 in
      match Linalg.mat_inv_spd ~jitter:1e-9 s00 with
      | Error e -> Error e
      | Ok s00_inv ->
          let s10_s00_inv = Linalg.mat_mul s10 s00_inv in
          let a = Linalg.mat_mul s10_s00_inv s01 in
          match Linalg.generalized_eigen_sym ~jitter:1e-9 a s11 with
          | Error e -> Error e
          | Ok eig ->
              let evals =
                Array.map (fun l -> Float.max 0.0 (Float.min 0.999999 l)) eig.values
              in
              let trace_stats = Array.make n 0.0 in
              let max_eig_stats = Array.make n 0.0 in
              let t_obs = float_of_int m in
              for i = 0 to n - 1 do
                max_eig_stats.(i) <- -.t_obs *. log (1.0 -. evals.(i));
                let s = ref 0.0 in
                for j = i to n - 1 do
                  s := !s +. (-.t_obs *. log (1.0 -. evals.(j)))
                done;
                trace_stats.(i) <- !s
              done;
              let trace_crit_5pct, max_eig_crit_5pct = johansen_crits_5pct n in
              let vecs =
                Array.init n (fun k -> Array.init n (fun i -> eig.vectors.(i).(k)))
              in
              let normalized_weights = phillips_normalize vecs.(0) in
              Ok {
                eigenvalues = evals;
                trace_stats;
                trace_crit_5pct;
                max_eig_stats;
                max_eig_crit_5pct;
                cointegrating_vectors = vecs;
                normalized_weights;
              }

let fit_ou_mle ~dt series =
  let n = Array.length series in
  if n < 10 then Error "Coint.fit_ou_mle: series too short"
  else
    let x0 = Array.sub series 0 (n - 1) in
    let x1 = Array.sub series 1 (n - 1) in
    let mx0 = Linalg.mean x0 and mx1 = Linalg.mean x1 in
    let num = ref 0.0 and den = ref 0.0 in
    for i = 0 to n - 2 do
      let dx = x0.(i) -. mx0 in
      num := !num +. (dx *. (x1.(i) -. mx1));
      den := !den +. (dx *. dx)
    done;
    if !den <= 1e-18 then Error "Coint.fit_ou_mle: degenerate variance"
    else
      let phi = !num /. !den in
      if not (Float.is_finite phi) || phi <= 0.0 || phi >= 1.0 then
        Error "non-stationary window"
      else
        let mu = -.log phi /. dt in
        let theta = mx1 -. (phi *. mx0) in
        let theta = theta /. (1.0 -. phi) in
        let e2 = 1.0 -. (phi *. phi) in
        let rss = ref 0.0 in
        for i = 0 to n - 2 do
          let res = x1.(i) -. (phi *. x0.(i)) -. (theta *. (1.0 -. phi)) in
          rss := !rss +. (res *. res)
        done;
        let var_eps = !rss /. float_of_int (max 1 (n - 2)) in
        let sigma = sqrt (max 1e-18 (var_eps *. 2.0 *. mu /. max 1e-12 e2)) in
        let half_life = log 2.0 /. mu in
        Ok ({ Types.theta; mu; sigma; dt }, half_life)
