# Benchmarks & Regime Ablation

## Commands:
- `opam exec -- dune exec ocaml-stat-arb -- --trials 5 --window 100 --seed 42`
- `opam exec -- dune exec ocaml-stat-arb -- --trials 100 --window 100 --seed 42`

---

## 100-Trial Sweep (`window = 100`, `n = 400`, `break_at = 200`, `seed = 42`)
| Regime | Strategy | NetPnL | Sharpe | MaxDD | AvgTrades | Win Rate | Avg Hold | Gated Bars |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Stationary OU | Leung-Li (ADF-Gated) | 0.086 | 0.35 | 0.111 | 1.00 | 63.7% | 60.4 | 251 |
| Stationary OU | Leung-Li (Unfiltered) | 0.183 | 0.42 | 0.225 | 2.38 | 78.9% | 137.3 | 0 |
| Stationary OU | Naive +/-2s Z-Score | 0.130 | 0.54 | 0.120 | 5.18 | 79.7% | 13.9 | 0 |
| Structural Break | Leung-Li (ADF-Gated) | -0.044 | -0.08 | 0.160 | 0.61 | 26.7% | 24.4 | 279 |
| Structural Break | Leung-Li (Unfiltered) | 0.293 | 0.38 | 0.639 | 7.52 | 57.2% | 30.1 | 0 |
| Structural Break | Naive +/-2s Z-Score | -1.342 | -1.50 | 1.728 | 4.21 | 54.9% | 50.3 | 0 |

---

## Takeaways
- **Fractional trade counts**: `AvgTrades` reports mean completed trades per trial (`0.61` in Regime 2 for ADF-gated Leung-Li), avoiding the integer-truncation artifact that previously hid sparse post-gate entries.
- **Tail-risk containment**: Naive z-score bands remain vulnerable to drift + volatility shocks (`-1.342` NetPnL, `-1.50` Sharpe, `1.728` MaxDD), whereas ADF-gated Leung-Li caps MaxDD at `0.160`.
- **Gate vs. capture trade-off**: The single-series 10% ADF gate cuts trade frequency sharply (`1.00` vs `2.38` in Regime 1; `0.61` vs `7.52` in Regime 2), trading some upside for lower drawdown.

---
