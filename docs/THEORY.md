# Theory, Econometrics & Numerical Safeguards

## 1. Cointegration & Mean-Reversion Testing (`lib/coint.ml`)
- **Engle–Granger ADF**: Runs ridge-stabilized OLS on lagged levels and differences, comparing $t$-stat against MacKinnon (1994/2010) asymptotic critical values. In `lib/backtest.ml`, rolling walk-forward windows use `~n_vars:1` and the 10% threshold (`res.t_stat < res.crit_10pct`) to avoid over-gating short windows.
- **Johansen VECM**: Builds cross-covariance matrices from $\Delta Z_t$ and $Z_{t-1}$, applies SPD jitter fallbacks, computes generalized symmetric eigenpairs ($V^\top B V = I$), evaluates trace and max-eigenvalue statistics against Osterwald-Lenum 5% critical values, and applies Phillips normalization for hedge weights.
- **Exact OU MLE**: Estimates discrete AR(1) slope $\hat{\phi}$ and rejects non-mean-reverting or explosive sub-windows ($\hat{\phi} \le 0$ or $\hat{\phi} \ge 1$) with `Error "non-stationary window"` instead of propagating `nan`.

---

## 2. Leung–Li Optimal Stopping (`lib/optimal_stopping.ml`)
For an Ornstein–Uhlenbeck spread $dX_t = \mu(\theta - X_t)\,dt + \sigma\,dW_t$, discount rate $r > 0$, and per-leg transaction cost $c \ge 0$:
- **Log-peak-shifted quadrature**: Evaluates $F(x)$, $G(x)$, and derivatives via $u = e^s$ composite 8-point Gauss–Legendre quadrature, keeping log-domain ratio scaling so large $|x - \theta|$ does not overflow or underflow.
- **Exit boundary ($b^* > \theta + c$)**: Solves $\Phi_{\text{exit}}(b^*) = F(b^*) - (b^* - c)F'(b^*) = 0$ with Brent's method.
- **Entry boundary ($d^* < \theta - c$)**: Solves $\Phi_{\text{entry}}(d^*) = 0$ using the value-matched liquidation scaling $A = (b^* - c)/F(b^*)$ passed from $b^*$.
- **Symmetric short bounds**: Reflects around $\theta$ so $b_{\text{short}}^* = 2\theta - d^*$ and $d_{\text{short}}^* = 2\theta - b^*$.
- **Infeasibility guard**: Returns `Error` from `solve_boundaries` when no valid bracket/root exists (including underflowed/degenerate cost regimes), keeping `backtest.ml` `Flat`.

---

## 3. Causal Walk-Forward Controls (`lib/backtest.ml`)
- Rolling windows strictly slice `[t - window, t - 1]`, verified by the prefix-invariance test in `test/test_stat_arb.ml`.
- **ADF regime gate**: `Leung_li_gated` requires the univariate ADF statistic to clear the 10% threshold (asymptotic MacKinnon $t_\rho < -2.57$; exact finite-sample `res.crit_10pct` is checked at runtime), throttling entries during drift/volatility breaks and explaining the lower `AvgTrades` in `docs/BENCHMARKS.md`.
- Marks existing positions to market across `[t - 1, t]`, charges round-trip costs on closes, and tracks net PnL, Sharpe, max drawdown, turnover, win rate, and average holding period.

---

