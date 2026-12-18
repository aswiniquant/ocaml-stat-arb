(* Composite Gauss-Legendre 8-point quadrature on [-1, 1] *)
let gl_nodes = [|
  -.0.9602898564975363; -.0.7966664774136267; -.0.5255324099163290; -.0.1834346424956498;
   0.1834346424956498;  0.5255324099163290;  0.7966664774136267;  0.9602898564975363;
|]
let gl_weights = [|
  0.1012285362903763; 0.2223810344533745; 0.3137066458778873; 0.3626837833783620;
  0.3626837833783620; 0.3137066458778873; 0.2223810344533745; 0.1012285362903763;
|]

let log_peak_integral ~alpha ~z =
  let u_star = 0.5 *. (z +. sqrt ((z *. z) +. (4.0 *. alpha))) in
  let u_star = Float.max 1e-12 u_star in
  let s_star = log u_star in
  let l_max = (alpha *. s_star) +. (z *. u_star) -. (0.5 *. u_star *. u_star) in
  let a = s_star -. 18.0 in
  let b = s_star +. 6.0 in
  let panels = 48 in
  let h = (b -. a) /. float_of_int panels in
  let half_h = 0.5 *. h in
  let total = ref 0.0 in
  for k = 0 to panels - 1 do
    let mid = a +. ((float_of_int k +. 0.5) *. h) in
    let acc = ref 0.0 in
    for i = 0 to Array.length gl_nodes - 1 do
      let s = mid +. (half_h *. gl_nodes.(i)) in
      let u = exp s in
      let log_val = (alpha *. s) +. (z *. u) -. (0.5 *. u *. u) -. l_max in
      let term = if log_val < -700.0 then 0.0 else exp log_val in
      acc := !acc +. (gl_weights.(i) *. term)
    done;
    total := !total +. (half_h *. !acc)
  done;
  (l_max, !total)

let z_scale (ou : Types.ou_params) x =
  sqrt (2.0 *. ou.mu /. (ou.sigma *. ou.sigma)) *. (x -. ou.theta)

let clamp_exp dlog =
  if dlog > 700.0 then exp 700.0
  else if dlog < -700.0 then 0.0
  else exp dlog

let log_f_parts ~(ou : Types.ou_params) ~r ~x =
  let p = Types.validate_ou_params_exn ou in
  Types.validate_positive_finite "r" r;
  let alpha = r /. p.mu in
  let z = z_scale p x in
  log_peak_integral ~alpha ~z

let log_f_prime_parts ~(ou : Types.ou_params) ~r ~x =
  let p = Types.validate_ou_params_exn ou in
  Types.validate_positive_finite "r" r;
  let scale = sqrt (2.0 *. p.mu /. (p.sigma *. p.sigma)) in
  let alpha = (r /. p.mu) +. 1.0 in
  let z = scale *. (x -. p.theta) in
  let l_max, integ = log_peak_integral ~alpha ~z in
  (l_max +. log scale, integ)

let eval_f ~(ou : Types.ou_params) ~r ~x =
  let l_max, integ = log_f_parts ~ou ~r ~x in
  clamp_exp l_max *. integ

let eval_f_prime ~(ou : Types.ou_params) ~r ~x =
  let l_max, integ = log_f_prime_parts ~ou ~r ~x in
  clamp_exp l_max *. integ

let eval_g ~(ou : Types.ou_params) ~r ~x =
  eval_f ~ou ~r ~x:((2.0 *. ou.theta) -. x)

let eval_g_prime ~(ou : Types.ou_params) ~r ~x =
  -.(eval_f_prime ~ou ~r ~x:((2.0 *. ou.theta) -. x))

let exit_residual ~(ou : Types.ou_params) ~r ~c ~b =
  let lf, if_ = log_f_parts ~ou ~r ~x:b in
  let lfp, ifp = log_f_prime_parts ~ou ~r ~x:b in
  if not (Float.is_finite lf && Float.is_finite lfp && if_ > 0.0 && ifp > 0.0) then
    nan
  else
    let ref_l = max lf lfp in
    let f_scaled = clamp_exp (lf -. ref_l) *. if_ in
    let fp_scaled = clamp_exp (lfp -. ref_l) *. ifp in
    f_scaled -. ((b -. c) *. fp_scaled)

let entry_residual_with_b ~(ou : Types.ou_params) ~r ~c ~b_star ~d =
  let lfb, ifb = log_f_parts ~ou ~r ~x:b_star in
  let lfd, ifd = log_f_parts ~ou ~r ~x:d in
  let lfpd, ifpd = log_f_prime_parts ~ou ~r ~x:d in
  let log_ratio_fd =
    if ifd > 0.0 && ifb > 0.0 then (lfd +. log ifd) -. (lfb +. log ifb) else -700.0
  in
  let log_ratio_fpd =
    if ifpd > 0.0 && ifb > 0.0 then (lfpd +. log ifpd) -. (lfb +. log ifb) else -700.0
  in
  let ratio_fd = clamp_exp log_ratio_fd in
  let ratio_fpd = clamp_exp log_ratio_fpd in
  let a_scale = b_star -. c in
  let v_d = a_scale *. ratio_fd in
  let vp_d = a_scale *. ratio_fpd in
  let x_g = (2.0 *. ou.theta) -. d in
  let lfg, ifg = log_f_parts ~ou ~r ~x:x_g in
  let lfpg, ifpg = log_f_prime_parts ~ou ~r ~x:x_g in
  let ref_g = max lfg lfpg in
  let g_scaled = clamp_exp (lfg -. ref_g) *. ifg in
  let gp_scaled = -.(clamp_exp (lfpg -. ref_g) *. ifpg) in
  (g_scaled *. (vp_d -. 1.0)) -. (gp_scaled *. (v_d -. d -. c))

let entry_residual ~(ou : Types.ou_params) ~r ~c ~d =
  let p = Types.validate_ou_params_exn ou in
  let sigma_eq = p.sigma /. sqrt (2.0 *. p.mu) in
  let b_star = p.theta +. c +. (1.5 *. sigma_eq) in
  entry_residual_with_b ~ou:p ~r ~c ~b_star ~d

let brent_root f ~lo ~hi ~tol ~max_iter =
  let a = ref lo and b = ref hi in
  let fa = ref (f !a) and fb = ref (f !b) in
  if not (Float.is_finite !fa && Float.is_finite !fb)
     || (abs_float !fa <= 1e-300 && abs_float !fb <= 1e-300)
     || (!fa *. !fb > 0.0) then None
  else
    let c = ref !a and fc = ref !fa in
    let step_d = ref (!b -. !a) and e = ref (!b -. !a) in
    let found = ref None in
    let iter = ref 0 in
    while !iter < max_iter && !found = None do
      incr iter;
      if !fb *. !fc > 0.0 then begin
        c := !a; fc := !fa; step_d := !b -. !a; e := !step_d
      end;
      if abs_float !fc < abs_float !fb then begin
        a := !b; b := !c; c := !a;
        fa := !fb; fb := !fc; fc := !fa
      end;
      let tol1 = (2.0 *. epsilon_float *. abs_float !b) +. (0.5 *. tol) in
      let xm = 0.5 *. (!c -. !b) in
      if abs_float xm <= tol1 || !fb = 0.0 then found := Some !b
      else begin
        if abs_float !e >= tol1 && abs_float !fa > abs_float !fb then begin
          let s = !fb /. !fa in
          let p, q =
            if !a = !c then (2.0 *. xm *. s, 1.0 -. s)
            else
              let q = !fc /. !fa and r = !fb /. !fc in
              (s *. ((2.0 *. xm *. q *. (q -. r)) -. ((!b -. !a) *. (r -. 1.0))),
               (q -. 1.0) *. (r -. 1.0) *. (s -. 1.0))
          in
          let p, q = if p > 0.0 then (-.p, q) else (p, -.q) in
          if (2.0 *. p) < min ((3.0 *. xm *. q) -. abs_float (tol1 *. q)) (abs_float (!e *. q)) then begin
            e := !step_d; step_d := p /. q
          end else begin
            step_d := xm; e := !step_d
          end
        end else begin
          step_d := xm; e := !step_d
        end;
        a := !b; fa := !fb;
        if abs_float !step_d > tol1 then b := !b +. !step_d
        else b := !b +. (if xm > 0.0 then tol1 else -.tol1);
        fb := f !b
      end
    done;
    !found

let solve_boundaries ~(ou : Types.ou_params) ~r ~c =
  let p = Types.validate_ou_params_exn ou in
  Types.validate_positive_finite "r" r;
  Types.validate_nonneg_finite "c" c;
  let sigma_eq = p.sigma /. sqrt (2.0 *. p.mu) in
  let lo_b = p.theta +. c +. 1e-4 in
  let hi_b = p.theta +. c +. (15.0 *. sigma_eq) in
  let f_exit b = exit_residual ~ou:p ~r ~c ~b in
  match brent_root f_exit ~lo:lo_b ~hi:hi_b ~tol:1e-11 ~max_iter:120 with
  | None -> Error "infeasible transaction cost: no exit boundary b* in bracket"
  | Some exit_long ->
      let f_entry d = entry_residual_with_b ~ou:p ~r ~c ~b_star:exit_long ~d in
      let hi_d = p.theta -. c -. 1e-4 in
      let rec find_d_bracket k =
        if k > 6 then None
        else
          let mult = 15.0 *. (2.0 ** float_of_int k) in
          let lo_d = p.theta -. c -. (mult *. sigma_eq) in
          let steps = 32 in
          let h = (hi_d -. lo_d) /. float_of_int steps in
          let prev_x = ref lo_d and prev_f = ref (f_entry lo_d) and found = ref None in
          for i = 1 to steps do
            if !found = None then begin
              let cur_x = lo_d +. (float_of_int i *. h) in
              let cur_f = f_entry cur_x in
              if !prev_f *. cur_f <= 0.0 then found := Some (!prev_x, cur_x, !prev_f, cur_f);
              prev_x := cur_x; prev_f := cur_f
            end
          done;
          match !found with Some pair -> Some pair | None -> find_d_bracket (k + 1)
      in
      match find_d_bracket 0 with
      | None -> Error "infeasible transaction cost: no entry boundary d* in bracket"
      | Some (lo_d, hi_d, _, _) ->
      match brent_root f_entry ~lo:lo_d ~hi:hi_d ~tol:1e-11 ~max_iter:120 with
      | None -> Error "infeasible transaction cost: no entry boundary d* in bracket"
      | Some entry_long ->
          let entry_short = (2.0 *. p.theta) -. entry_long in
          let exit_short = (2.0 *. p.theta) -. exit_long in
          Ok {
            Types.entry_long;
            exit_long;
            entry_short;
            exit_short;
            theta = p.theta;
          }
