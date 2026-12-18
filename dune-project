(lang dune 3.16)
(name ocaml_stat_arb)
(generate_opam_files)

(package
 (name ocaml_stat_arb)
 (synopsis "Cross-asset statistical arbitrage, Johansen cointegration, and Leung-Li optimal stopping in OCaml")
 (depends
  (ocaml (>= 5.1))
  (dune (>= 3.16))
  (alcotest :with-test)))
