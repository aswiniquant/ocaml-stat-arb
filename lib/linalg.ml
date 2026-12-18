type eig_sym = {
  values : float array;
  vectors : float array array;
}

let mean x =
  let n = Array.length x in
  if n = 0 then 0.0
  else
    let s = ref 0.0 in
    for i = 0 to n - 1 do s := !s +. x.(i) done;
    !s /. float_of_int n

let variance x =
  let n = Array.length x in
  if n <= 1 then 0.0
  else
    let m = mean x in
    let s = ref 0.0 in
    for i = 0 to n - 1 do
      let d = x.(i) -. m in
      s := !s +. (d *. d)
    done;
    !s /. float_of_int (n - 1)

let covariance x y =
  let n = min (Array.length x) (Array.length y) in
  if n <= 1 then 0.0
  else
    let mx = mean x and my = mean y in
    let s = ref 0.0 in
    for i = 0 to n - 1 do
      s := !s +. ((x.(i) -. mx) *. (y.(i) -. my))
    done;
    !s /. float_of_int (n - 1)

let dot a b =
  let n = Array.length a in
  let s = ref 0.0 in
  for i = 0 to n - 1 do s := !s +. (a.(i) *. b.(i)) done;
  !s

let mat_transpose a =
  let m = Array.length a in
  if m = 0 then [||]
  else
    let n = Array.length a.(0) in
    Array.init n (fun j -> Array.init m (fun i -> a.(i).(j)))

let mat_mul a b =
  let m = Array.length a in
  if m = 0 then [||]
  else
    let k_dim = Array.length a.(0) in
    let n = Array.length b.(0) in
    let bt = mat_transpose b in
    Array.init m (fun i ->
        Array.init n (fun j ->
            let s = ref 0.0 in
            for k = 0 to k_dim - 1 do s := !s +. (a.(i).(k) *. bt.(j).(k)) done;
            !s))

let mat_vec a x =
  Array.map (fun row -> dot row x) a

let cholesky ?(jitter = 1e-12) a =
  let n = Array.length a in
  if n = 0 then Error "Linalg.cholesky: empty matrix"
  else
    let l = Array.make_matrix n n 0.0 in
    let rec build i ok =
      if not ok then false
      else if i = n then true
      else
        let rec build_j j =
          if j > i then true
          else
            let sum = ref 0.0 in
            for k = 0 to j - 1 do
              sum := !sum +. (l.(i).(k) *. l.(j).(k))
            done;
            let diag_jitter = if i = j then jitter else 0.0 in
            if i = j then
              let rem = a.(i).(i) +. diag_jitter -. !sum in
              if not (Float.is_finite rem) || rem <= 0.0 then false
              else begin
                l.(i).(i) <- sqrt rem;
                build_j (j + 1)
              end
            else begin
              let ljj = l.(j).(j) in
              if abs_float ljj <= 1e-18 then false
              else begin
                l.(i).(j) <- (a.(i).(j) -. !sum) /. ljj;
                build_j (j + 1)
              end
            end
        in
        if build_j 0 then build (i + 1) true else false
    in
    if build 0 true then Ok l else Error "Linalg.cholesky: matrix not SPD even with jitter"

let solve_spd ?(jitter = 1e-12) a rhs =
  match cholesky ~jitter a with
  | Error e -> Error e
  | Ok l ->
      let n = Array.length l in
      let y = Array.make n 0.0 in
      for i = 0 to n - 1 do
        let s = ref rhs.(i) in
        for k = 0 to i - 1 do s := !s -. (l.(i).(k) *. y.(k)) done;
        y.(i) <- !s /. l.(i).(i)
      done;
      let x = Array.make n 0.0 in
      for i = n - 1 downto 0 do
        let s = ref y.(i) in
        for k = i + 1 to n - 1 do s := !s -. (l.(k).(i) *. x.(k)) done;
        x.(i) <- !s /. l.(i).(i)
      done;
      Ok x

let mat_inv_spd ?(jitter = 1e-12) a =
  let n = Array.length a in
  let inv = Array.make_matrix n n 0.0 in
  let rec solve_cols col =
    if col = n then Ok inv
    else
      let e = Array.make n 0.0 in
      e.(col) <- 1.0;
      match solve_spd ~jitter a e with
      | Error err -> Error err
      | Ok x ->
          for i = 0 to n - 1 do inv.(i).(col) <- x.(i) done;
          solve_cols (col + 1)
  in
  solve_cols 0

let jacobi_eigen ?(max_iter = 500) ?(tol = 1e-12) a =
  let n = Array.length a in
  if n = 0 then Error "Linalg.jacobi_eigen: empty matrix"
  else
    let s = Array.init n (fun i -> Array.init n (fun j -> 0.5 *. (a.(i).(j) +. a.(j).(i)))) in
    let v = Array.make_matrix n n 0.0 in
    for i = 0 to n - 1 do v.(i).(i) <- 1.0 done;
    let rec sweep iter =
      if iter >= max_iter then ()
      else
        let p = ref 0 and q = ref 1 and max_off = ref 0.0 in
        for i = 0 to n - 1 do
          for j = i + 1 to n - 1 do
            let av = abs_float s.(i).(j) in
            if av > !max_off then begin
              max_off := av; p := i; q := j
            end
          done
        done;
        if !max_off <= tol then ()
        else
          let ip = !p and iq = !q in
          let app = s.(ip).(ip) and aqq = s.(iq).(iq) and apq = s.(ip).(iq) in
          let tau = (aqq -. app) /. (2.0 *. apq) in
          let t =
            if tau >= 0.0 then 1.0 /. (tau +. sqrt (1.0 +. (tau *. tau)))
            else -.1.0 /. (-.tau +. sqrt (1.0 +. (tau *. tau)))
          in
          let c = 1.0 /. sqrt (1.0 +. (t *. t)) in
          let sn = t *. c in
          s.(ip).(ip) <- app -. (t *. apq);
          s.(iq).(iq) <- aqq +. (t *. apq);
          s.(ip).(iq) <- 0.0;
          s.(iq).(ip) <- 0.0;
          for r = 0 to n - 1 do
            if r <> ip && r <> iq then begin
              let srp = s.(r).(ip) and srq = s.(r).(iq) in
              s.(r).(ip) <- (c *. srp) -. (sn *. srq);
              s.(ip).(r) <- s.(r).(ip);
              s.(r).(iq) <- (sn *. srp) +. (c *. srq);
              s.(iq).(r) <- s.(r).(iq)
            end
          done;
          for r = 0 to n - 1 do
            let vrp = v.(r).(ip) and vrq = v.(r).(iq) in
            v.(r).(ip) <- (c *. vrp) -. (sn *. vrq);
            v.(r).(iq) <- (sn *. vrp) +. (c *. vrq)
          done;
          sweep (iter + 1)
    in
    sweep 0;
    let values = Array.init n (fun i -> s.(i).(i)) in
    let idx = Array.init n Fun.id in
    Array.sort (fun i j -> compare values.(j) values.(i)) idx;
    let sorted_vals = Array.init n (fun k -> values.(idx.(k))) in
    let sorted_vecs = Array.init n (fun i -> Array.init n (fun k -> v.(i).(idx.(k)))) in
    Ok { values = sorted_vals; vectors = sorted_vecs }

let ols ?(ridge = 1e-12) x y =
  let n = Array.length x in
  if n = 0 || Array.length y <> n then Error "Linalg.ols: dimension mismatch"
  else
    let p = Array.length x.(0) in
    let xtx = Array.make_matrix p p 0.0 in
    let xty = Array.make p 0.0 in
    for i = 0 to n - 1 do
      let xi = x.(i) and yi = y.(i) in
      for j = 0 to p - 1 do
        xty.(j) <- xty.(j) +. (xi.(j) *. yi);
        for k = j to p - 1 do
          let v = xi.(j) *. xi.(k) in
          xtx.(j).(k) <- xtx.(j).(k) +. v;
          if j <> k then xtx.(k).(j) <- xtx.(k).(j) +. v
        done
      done
    done;
    for j = 0 to p - 1 do xtx.(j).(j) <- xtx.(j).(j) +. ridge done;
    solve_spd ~jitter:0.0 xtx xty

let generalized_eigen_sym ?(jitter = 1e-12) a b =
  match jacobi_eigen b with
  | Error e -> Error e
  | Ok eb ->
      let n = Array.length eb.values in
      let b_inv_sqrt = Array.make_matrix n n 0.0 in
      let ok = ref true in
      for k = 0 to n - 1 do
        let lam = eb.values.(k) +. jitter in
        if lam <= 1e-15 then ok := false
        else
          let inv_s = 1.0 /. sqrt lam in
          for i = 0 to n - 1 do
            for j = 0 to n - 1 do
              b_inv_sqrt.(i).(j) <-
                b_inv_sqrt.(i).(j) +. (eb.vectors.(i).(k) *. inv_s *. eb.vectors.(j).(k))
            done
          done
      done;
      if not !ok then Error "Linalg.generalized_eigen_sym: B not positive definite"
      else
        let c = mat_mul (mat_mul b_inv_sqrt a) b_inv_sqrt in
        match jacobi_eigen c with
        | Error e -> Error e
        | Ok ec ->
            let vecs = mat_mul b_inv_sqrt ec.vectors in
            Ok { values = ec.values; vectors = vecs }
