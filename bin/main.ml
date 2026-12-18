open Stat_arb

type aggregate_row = {
  total_net_pnl : float;
  sharpe : float;
  max_drawdown : float;
  avg_trades : float;
  win_rate : float;
  avg_holding_bars : float;
  gated_bars : int;
}

let print_row label (r : aggregate_row) =
  Printf.printf
    "  %-24s | NetPnL: %8.3f | Sharpe: %6.2f | MaxDD: %7.3f | AvgTrades: %5.2f | Win: %5.1f%% | Hold: %5.1f | Gated: %3d\n%!"
    label r.total_net_pnl r.sharpe r.max_drawdown r.avg_trades (r.win_rate *. 100.0)
    r.avg_holding_bars r.gated_bars

let () =
  let trials = ref 5 in
  let seed = ref 42 in
  let window = ref 100 in
  let args = Array.to_list Sys.argv |> List.tl in
  let rec parse = function
    | "--trials" :: n :: rest -> trials := int_of_string n; parse rest
    | "--seed" :: s :: rest -> seed := int_of_string s; parse rest
    | "--window" :: w :: rest -> window := int_of_string w; parse rest
    | _ :: rest -> parse rest
    | [] -> ()
  in
  parse args;

  let ou = { Types.theta = 0.0; mu = 18.0; sigma = 0.35; dt = 1.0 /. 252.0 } in
  let base_cfg = { Types.default_execution_config with window = !window; tx_cost = 0.02 } in

  let run_regime title ~break_at ~drift_shock ~vol_mult =
    Printf.printf "\n=== %s (trials=%d, seed=%d) ===\n%!" title !trials !seed;
    let strategies = [
      ("Leung-Li (ADF-Gated)", Backtest.Leung_li_gated, true);
      ("Leung-Li (Unfiltered)", Backtest.Leung_li_unfiltered, false);
      ("Naive +/-2s Z-Score", Backtest.Z_score_band, false);
    ] in
    List.iter (fun (name, strat, gate) ->
      let cfg = { base_cfg with adf_gate = gate } in
      let sum_pnl = ref 0.0 and sum_sr = ref 0.0 and sum_dd = ref 0.0 in
      let sum_tr = ref 0 and sum_win = ref 0.0 in
      let sum_hold = ref 0.0 and sum_gated = ref 0 in
      for i = 0 to !trials - 1 do
        let path =
          Backtest.simulate_ou_path ~seed:(!seed + (i * 1009)) ~n:400 ~ou
            ~break_at ~drift_shock ~vol_mult
        in
        match Backtest.run_walk_forward ~config:cfg ~strategy:strat ~spread:path with
        | Ok res ->
            sum_pnl := !sum_pnl +. res.metrics.total_net_pnl;
            sum_sr := !sum_sr +. res.metrics.sharpe;
            sum_dd := !sum_dd +. res.metrics.max_drawdown;
            sum_tr := !sum_tr + res.metrics.trade_count;
            sum_win := !sum_win +. res.metrics.win_rate;
            sum_hold := !sum_hold +. res.metrics.avg_holding_bars;
            sum_gated := !sum_gated + res.metrics.gated_bars
        | Error _ -> ()
      done;
      let f = float_of_int (max 1 !trials) in
      print_row name {
        total_net_pnl = !sum_pnl /. f;
        sharpe = !sum_sr /. f;
        max_drawdown = !sum_dd /. f;
        avg_trades = float_of_int !sum_tr /. f;
        win_rate = !sum_win /. f;
        avg_holding_bars = !sum_hold /. f;
        gated_bars = !sum_gated / max 1 !trials;
      }
    ) strategies
  in

  run_regime "Regime 1: Stationary OU Spread" ~break_at:None ~drift_shock:0.0 ~vol_mult:1.0;
  run_regime "Regime 2: Mid-Sample Structural Break (Drift + Vol Shock)"
    ~break_at:(Some 200) ~drift_shock:2.4 ~vol_mult:2.5
