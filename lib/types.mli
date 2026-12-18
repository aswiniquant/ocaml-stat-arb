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

val validate_positive_finite : string -> float -> unit
val validate_nonneg_finite : string -> float -> unit
val validate_ou_params_exn : ou_params -> ou_params
val validate_execution_config_exn : execution_config -> execution_config
val default_execution_config : execution_config
