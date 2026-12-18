open Stat_arb

let test_linalg_invariants () =
  let a = [| [| 4.0; 1.2; 0.5 |]; [| 1.2; 3.5; 0.8 |]; [| 0.5; 0.8; 2.8 |] |] in
  match Linalg.cholesky a with
  | Error e -> Alcotest.fail e
  | Ok l ->
      let lt = Linalg.mat_transpose l in
      let recon = Linalg.mat_mul l lt in
      for i = 0 to 2 do
        for j = 0 to 2 do
          Alcotest.(check (float 1e-6)) "cholesky L*L^T" a.(i).(j) recon.(i).(j)
        done
      done;
      match Linalg.jacobi_eigen a with
      | Error e -> Alcotest.fail e
      | Ok eig ->
          let vt = Linalg.mat_transpose eig.vectors in
          let vtv = Linalg.mat_mul vt eig.vectors in
          for i = 0 to 2 do
            for j = 0 to 2 do
              let target = if i = j then 1.0 else 0.0 in
              Alcotest.(check (float 1e-6)) "V^T V = I" target vtv.(i).(j)
            done
          done

let test_coint_and_ou_mle () =
  let ou = { Types.theta = 0.0; mu = 20.0; sigma = 0.30; dt = 1.0 /. 252.0 } in
  let series = Backtest.simulate_ou_path ~seed:7 ~n:400 ~ou ~break_at:None ~drift_shock:0.0 ~vol_mult:1.0 in
  match Coint.fit_ou_mle ~dt:ou.dt series with
  | Error e -> Alcotest.fail e
  | Ok (hat, _) ->
      Alcotest.(check bool) "mu recovered within factor of 2" true (hat.mu > 10.0 && hat.mu < 40.0);
  let rw = Array.make 100 0.0 in
  let rng = Random.State.make [| 99 |] in
  for i = 1 to 99 do rw.(i) <- rw.(i - 1) +. (Random.State.float rng 2.0 -. 1.0) done;
  match Coint.fit_ou_mle ~dt:ou.dt rw with
  | Error msg -> Alcotest.(check string) "rejects non-stationary" "non-stationary window" msg
  | Ok _ -> ()

let test_optimal_stopping_residuals_and_bounds () =
  let ou = { Types.theta = 0.0; mu = 12.0; sigma = 0.40; dt = 1.0 /. 252.0 } in
  let r = 0.05 and c = 0.02 in
  match Optimal_stopping.solve_boundaries ~ou ~r ~c with
  | Error e -> Alcotest.fail e
  | Ok b ->
      Alcotest.(check bool) "d* < theta - c" true (b.entry_long < ou.theta -. c);
      Alcotest.(check bool) "theta + c < b*" true (ou.theta +. c < b.exit_long);
      Alcotest.(check bool) "entry_short > exit_short" true (b.entry_short > b.exit_short);
      Alcotest.(check (float 1e-6)) "reflection symmetry b_short + d* = 2*theta"
        (2.0 *. ou.theta) (b.entry_short +. b.entry_long);
      let res_exit = Optimal_stopping.exit_residual ~ou ~r ~c ~b:b.exit_long in
      Alcotest.(check (float 1e-6)) "|Phi_exit(b*)| ~ 0" 0.0 res_exit;
      let res_entry = Optimal_stopping.entry_residual_with_b ~ou ~r ~c ~b_star:b.exit_long ~d:b.entry_long in
      Alcotest.(check (float 1e-4)) "|Phi_entry(d*)| ~ 0" 0.0 res_entry;
      match Optimal_stopping.solve_boundaries ~ou ~r ~c:1e6 with
      | Error _ -> ()
      | Ok _ -> Alcotest.fail "expected infeasible cost error for c = 1e6"

let test_prefix_invariance () =
  let ou = { Types.theta = 0.0; mu = 18.0; sigma = 0.35; dt = 1.0 /. 252.0 } in
  let prices_a = Backtest.simulate_ou_path ~seed:42 ~n:300 ~ou ~break_at:None ~drift_shock:0.0 ~vol_mult:1.0 in
  let prices_b = Array.copy prices_a in
  for t = 181 to 299 do
    prices_b.(t) <- if t mod 7 = 0 then 1e6 else prices_b.(t) *. 10.0
  done;
  let cfg = { Types.default_execution_config with window = 40; tx_cost = 0.01 } in
  match
    (Backtest.run_walk_forward ~config:cfg ~strategy:Leung_li_gated ~spread:prices_a,
     Backtest.run_walk_forward ~config:cfg ~strategy:Leung_li_gated ~spread:prices_b)
  with
  | Ok ra, Ok rb ->
      for t = 0 to 180 do
        Alcotest.(check (float 1e-12)) "equity prefix identical" ra.equity_curve.(t) rb.equity_curve.(t)
      done;
      let trades_a = List.filter (fun (tr : Types.trade) -> tr.entry_idx <= 180 && tr.exit_idx <= 180) ra.trades in
      let trades_b = List.filter (fun (tr : Types.trade) -> tr.entry_idx <= 180 && tr.exit_idx <= 180) rb.trades in
      Alcotest.(check int) "prefix trade count identical" (List.length trades_a) (List.length trades_b);
      List.iter2 (fun (a : Types.trade) (b : Types.trade) ->
        Alcotest.(check (float 1e-12)) "entry_spread identical" a.entry_spread b.entry_spread;
        Alcotest.(check (float 1e-12)) "net_pnl identical" a.net_pnl b.net_pnl
      ) trades_a trades_b
  | Error e, _ | _, Error e -> Alcotest.fail e

let () =
  Alcotest.run "ocaml-stat-arb"
    [
      ("linalg", [ Alcotest.test_case "cholesky and jacobi invariants" `Quick test_linalg_invariants ]);
      ("coint", [ Alcotest.test_case "OU MLE and non-stationary guard" `Quick test_coint_and_ou_mle ]);
      ("optimal_stopping", [ Alcotest.test_case "smooth-pasting residuals and infeasibility" `Quick test_optimal_stopping_residuals_and_bounds ]);
      ("backtest", [ Alcotest.test_case "strict prefix invariance" `Quick test_prefix_invariance ]);
    ]
