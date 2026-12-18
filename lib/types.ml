type ou_params = {
  theta : float;
  mu : float;
  sigma : float;
  dt : float;
}

type stopping_bounds = {
  entry_long : float;
  exit_long : float;
  entry_short : float;
  exit_short : float;
  theta : float;
}

type execution_config = {
  window : int;
  step : int;
  discount_rate : float;
  tx_cost : float;
  borrow_rate_per_bar : float;
  adf_gate : bool;
  z_entry : float;
  z_exit : float;
}

type side = Flat | Long | Short

type trade = {
  side : side;
  entry_idx : int;
  exit_idx : int;
  entry_spread : float;
  exit_spread : float;
  gross_pnl : float;
  cost_pnl : float;
  net_pnl : float;
  holding_bars : int;
}

type backtest_metrics = {
  total_net_pnl : float;
  sharpe : float;
  max_drawdown : float;
  turnover : float;
  win_rate : float;
  avg_holding_bars : float;
  trade_count : int;
  gated_bars : int;
}

type backtest_result = {
  spread : float array;
  positions : side array;
  equity_curve : float array;
  trades : trade list;
  metrics : backtest_metrics;
}

let validate_positive_finite name x =
  if not (Float.is_finite x && x > 0.0) then
    invalid_arg (Printf.sprintf "Types.%s must be finite and > 0" name)

let validate_nonneg_finite name x =
  if not (Float.is_finite x && x >= 0.0) then
    invalid_arg (Printf.sprintf "Types.%s must be finite and >= 0" name)

let validate_ou_params_exn (p : ou_params) : ou_params =
  if not (Float.is_finite p.theta) then invalid_arg "Types.ou_params.theta";
  validate_positive_finite "ou_params.mu" p.mu;
  validate_positive_finite "ou_params.sigma" p.sigma;
  validate_positive_finite "ou_params.dt" p.dt;
  p

let validate_execution_config_exn (c : execution_config) : execution_config =
  if c.window <= 2 then invalid_arg "Types.execution_config.window must be > 2";
  if c.step <= 0 then invalid_arg "Types.execution_config.step must be > 0";
  validate_positive_finite "execution_config.discount_rate" c.discount_rate;
  validate_nonneg_finite "execution_config.tx_cost" c.tx_cost;
  validate_nonneg_finite "execution_config.borrow_rate_per_bar" c.borrow_rate_per_bar;
  validate_positive_finite "execution_config.z_entry" c.z_entry;
  validate_nonneg_finite "execution_config.z_exit" c.z_exit;
  c

let default_execution_config : execution_config = {
  window = 60;
  step = 1;
  discount_rate = 0.05;
  tx_cost = 0.01;
  borrow_rate_per_bar = 0.0;
  adf_gate = true;
  z_entry = 2.0;
  z_exit = 0.5;
}
