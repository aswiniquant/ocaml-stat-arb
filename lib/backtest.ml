type strategy =
  | Leung_li_gated
  | Leung_li_unfiltered
  | Z_score_band

let box_muller rng =
  let u1 = max 1e-12 (Random.State.float rng 1.0) in
  let u2 = Random.State.float rng 1.0 in
  sqrt (-2.0 *. log u1) *. cos (2.0 *. Float.pi *. u2)

let simulate_ou_path ~seed ~n ~ou ~break_at ~drift_shock ~vol_mult =
  let p = Types.validate_ou_params_exn ou in
  let rng = Random.State.make [| seed |] in
  let x = Array.make n p.theta in
  let e_decay = exp (-.p.mu *. p.dt) in
  let sd = p.sigma *. sqrt ((1.0 -. (e_decay *. e_decay)) /. (2.0 *. p.mu)) in
  for t = 1 to n - 1 do
    let is_broken = match break_at with Some k -> t >= k | None -> false in
    let z = box_muller rng in
    if not is_broken then
      x.(t) <- p.theta +. (e_decay *. (x.(t - 1) -. p.theta)) +. (sd *. z)
    else
      x.(t) <- x.(t - 1) +. (drift_shock *. p.dt) +. (sd *. vol_mult *. z)
  done;
  x

let compute_metrics ~spread ~positions ~equity_curve ~trades ~gated_bars =
  let n = Array.length equity_curve in
  let rets = Array.init (max 0 (n - 1)) (fun i -> equity_curve.(i + 1) -. equity_curve.(i)) in
  let mean_r = Linalg.mean rets in
  let std_r = sqrt (max 1e-18 (Linalg.variance rets)) in
  let sharpe = (mean_r /. std_r) *. sqrt 252.0 in
  let peak = ref equity_curve.(0) and max_dd = ref 0.0 in
  for i = 1 to n - 1 do
    if equity_curve.(i) > !peak then peak := equity_curve.(i);
    let dd = !peak -. equity_curve.(i) in
    if dd > !max_dd then max_dd := dd
  done;
  let flips = ref 0 in
  for t = 1 to Array.length positions - 1 do
    if positions.(t) <> positions.(t - 1) then incr flips
  done;
  let turnover = float_of_int !flips /. float_of_int (max 1 (n - 1)) in
  let trade_count = List.length trades in
  let wins = List.fold_left (fun acc (tr : Types.trade) -> if tr.net_pnl > 0.0 then acc + 1 else acc) 0 trades in
  let hold_sum = List.fold_left (fun acc (tr : Types.trade) -> acc + tr.holding_bars) 0 trades in
  let win_rate = if trade_count = 0 then 0.0 else float_of_int wins /. float_of_int trade_count in
  let avg_holding_bars = if trade_count = 0 then 0.0 else float_of_int hold_sum /. float_of_int trade_count in
  let total_net_pnl = equity_curve.(n - 1) -. equity_curve.(0) in
  let _ = spread in
  {
    Types.total_net_pnl;
    sharpe;
    max_drawdown = !max_dd;
    turnover;
    win_rate;
    avg_holding_bars;
    trade_count;
    gated_bars;
  }

let run_walk_forward ~(config : Types.execution_config) ~(strategy : strategy) ~spread =
  let cfg = Types.validate_execution_config_exn config in
  let n = Array.length spread in
  if n <= cfg.window + 2 then Error "Backtest.run_walk_forward: series shorter than window"
  else
    let positions = Array.make n Types.Flat in
    let equity = Array.make n 0.0 in
    let trades = ref [] in
    let gated_bars = ref 0 in
    let cur_pos = ref Types.Flat in
    let entry_idx = ref 0 in
    let entry_spread = ref 0.0 in
    let cash = ref 0.0 in
    let dt = 1.0 /. 252.0 in
    let close_trade exit_i exit_s =
      let gross =
        match !cur_pos with
        | Types.Long -> exit_s -. !entry_spread
        | Types.Short -> !entry_spread -. exit_s
        | Types.Flat -> 0.0
      in
      let cost = 2.0 *. cfg.tx_cost in
      let net = gross -. cost in
      cash := !cash -. cfg.tx_cost;
      trades := {
        Types.side = !cur_pos;
        entry_idx = !entry_idx;
        exit_idx = exit_i;
        entry_spread = !entry_spread;
        exit_spread = exit_s;
        gross_pnl = gross;
        cost_pnl = cost;
        net_pnl = net;
        holding_bars = max 1 (exit_i - !entry_idx);
      } :: !trades;
      cur_pos := Types.Flat
    in
    for t = 1 to n - 1 do
      (* Mark-to-market previous position across [t-1, t] *)
      let delta_s = spread.(t) -. spread.(t - 1) in
      let mtm =
        match !cur_pos with
        | Types.Long -> delta_s
        | Types.Short -> -.delta_s -. cfg.borrow_rate_per_bar
        | Types.Flat -> 0.0
      in
      cash := !cash +. mtm;

      if t >= cfg.window then begin
        (* Strict causal window: [t - window, t - 1] *)
        let win = Array.sub spread (t - cfg.window) cfg.window in
        let adf_ok =
          match Coint.adf_test ~lags:1 ~n_vars:1 win with
          | Ok res -> res.t_stat < res.crit_10pct
          | Error _ -> false
        in
        let can_enter =
          match strategy with
          | Leung_li_gated -> if cfg.adf_gate then adf_ok else true
          | Leung_li_unfiltered -> true
          | Z_score_band -> if cfg.adf_gate then adf_ok else true
        in
        if not can_enter then incr gated_bars;

        match strategy with
        | Z_score_band ->
            let m = Linalg.mean win in
            let sd = sqrt (max 1e-12 (Linalg.variance win)) in
            let z = (spread.(t - 1) -. m) /. sd in
            begin match !cur_pos with
            | Types.Long when abs_float z <= cfg.z_exit -> close_trade t spread.(t)
            | Types.Short when abs_float z <= cfg.z_exit -> close_trade t spread.(t)
            | Types.Flat when can_enter && z <= -.cfg.z_entry ->
                cur_pos := Types.Long; entry_idx := t; entry_spread := spread.(t);
                cash := !cash -. cfg.tx_cost
            | Types.Flat when can_enter && z >= cfg.z_entry ->
                cur_pos := Types.Short; entry_idx := t; entry_spread := spread.(t);
                cash := !cash -. cfg.tx_cost
            | _ -> ()
            end
        | Leung_li_gated | Leung_li_unfiltered ->
            begin match Coint.fit_ou_mle ~dt win with
            | Error _ ->
                if !cur_pos <> Types.Flat then close_trade t spread.(t)
            | Ok (ou, _) ->
                begin match Optimal_stopping.solve_boundaries ~ou ~r:cfg.discount_rate ~c:cfg.tx_cost with
                | Error _ ->
                    if !cur_pos <> Types.Flat then close_trade t spread.(t)
                | Ok b ->
                    let s_prev = spread.(t - 1) in
                    begin match !cur_pos with
                    | Types.Long when s_prev >= b.exit_long -> close_trade t spread.(t)
                    | Types.Short when s_prev <= b.exit_short -> close_trade t spread.(t)
                    | Types.Flat when can_enter && s_prev <= b.entry_long ->
                        cur_pos := Types.Long; entry_idx := t; entry_spread := spread.(t);
                        cash := !cash -. cfg.tx_cost
                    | Types.Flat when can_enter && s_prev >= b.entry_short ->
                        cur_pos := Types.Short; entry_idx := t; entry_spread := spread.(t);
                        cash := !cash -. cfg.tx_cost
                    | _ -> ()
                    end
                end
            end
      end;
      positions.(t) <- !cur_pos;
      equity.(t) <- !cash
    done;
    if !cur_pos <> Types.Flat then close_trade (n - 1) spread.(n - 1);
    let trades = List.rev !trades in
    let metrics = compute_metrics ~spread ~positions ~equity_curve:equity ~trades ~gated_bars:!gated_bars in
    Ok { Types.spread; positions; equity_curve = equity; trades; metrics }
