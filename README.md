[![CI](https://github.com/aswiniquant/ocaml-stat-arb/actions/workflows/ci.yml/badge.svg)](https://github.com/aswiniquant/ocaml-stat-arb/actions/workflows/ci.yml)

# `ocaml-stat-arb`
Cross-asset statistical arbitrage, Johansen cointegration, and Leung–Li (2015) optimal-stopping execution in OCaml.

---

![Spread and Leung-Li Optimal Boundaries](docs/assets/stat_arb_boundaries.png)

| Regime (`trials=100`, `n=400`) | Strategy | Net PnL | Sharpe | MaxDD | AvgTrades |
| --- | --- | --- | --- | --- | --- |
| Stationary OU | ADF-gated Leung-Li | `0.086` | `0.35` | `0.111` | `1.00` |
| Stationary OU | Unfiltered Leung-Li | `0.183` | `2.38` | — | `2.38` |
| Stationary OU | ±2σ baseline | `0.130` | — | — | `5.18` |
| Structural Break | ADF-gated Leung-Li | `-0.044` | `0.160` | — | `0.61` |
| Structural Break | Unfiltered Leung-Li | `0.293` | `0.639` | — | `7.52` |
| Structural Break | ±2σ baseline | `-1.342` | — | `1.728` | `4.21` |

<details>
<summary>CLI &amp; verification snapshot</summary>

```text
opam exec -- dune runtest
opam exec -- dune exec ocaml-stat-arb -- --trials 100 --window 100 --seed 42
```

</details>

---

## Architecture
- `lib/types.mli` / `lib/types.ml`: Core OU, boundary, execution, trade, and backtest metric types.
- `lib/linalg.mli` / `lib/linalg.ml`: Jittered Cholesky, Jacobi eigensolver (`max_iter = 500`), ridge OLS, and generalized symmetric eigensolver.
- `lib/coint.mli` / `lib/coint.ml`: Engle–Granger ADF (MacKinnon critical values), $N$-asset Johansen (Osterwald-Lenum 5% critical values, Phillips normalization), and exact OU MLE with non-stationary guards.
- `lib/optimal_stopping.mli` / `lib/optimal_stopping.ml`: Log-peak-shifted quadrature, symmetric Leung–Li boundaries, infeasibility checks, and Brent root-finding.
- `lib/backtest.mli` / `lib/backtest.ml`: Causal walk-forward engine with ADF-gated, unfiltered, and `±2σ` baselines plus structural-break simulation.
- `bin/main.ml`: CLI regime sweep (`--trials`, `--window`, `--seed`), reporting mean completed trades per trial (`AvgTrades`).
- `test/test_stat_arb.ml`: Alcotest invariant, smooth-pasting residual, infeasibility, and strict prefix-invariance tests.

---

## Benchmark Snapshot (`trials = 100`, `window = 100`, `n = 400`, `seed = 42`)

- **Stationary OU**: ADF-gated Leung-Li `0.086` NetPnL (`0.35` Sharpe, `0.111` MaxDD, `1.00` AvgTrades) vs. unfiltered `0.183` (`2.38` AvgTrades) vs. $\pm 2\sigma$ `0.130` (`5.18` AvgTrades).
- **Structural Break**: ADF-gated Leung-Li `-0.044` NetPnL (`0.160` MaxDD, `0.61` AvgTrades) vs. unfiltered `0.293` (`0.639` MaxDD, `7.52` AvgTrades) vs. $\pm 2\sigma$ `-1.342` (`1.728` MaxDD, `4.21` AvgTrades).

See [docs/THEORY.md](docs/THEORY.md) and [docs/BENCHMARKS.md](docs/BENCHMARKS.md) for full details.

---

## Build & Test
```bash
opam exec -- dune build --profile=dev
opam exec -- dune build --profile=release @all
opam exec -- dune runtest
opam exec -- dune exec ocaml-stat-arb -- --trials 100 --window 100 --seed 42
```

---
