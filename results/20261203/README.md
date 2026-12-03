# Results, 3 December 2026: final mgcv model

These are the probability-of-enhancement plots from round 5 (job 57008274, run `round5/run_20261203T095216Z`).

- `F1_pacific.png`, `F1_redsea.png`: **the final model** (ordinal, Region depth curves, dT, anchored date and cast offsets, fitted on all 1,080 casts), drawn over all casts.
- `observed_pacific.png`, `observed_redsea.png`: the observed share of casts in each enhancement bin by depth.
- `compare_1.5x.png`, `compare_3x.png`, `compare_6x.png`: observed (black) against Q1 (the 75% fit), K1 (one binomial model per threshold), F1 and FK1, for each threshold.
- `FK1_pacific.png`: the rejected per-threshold model, which has jagged bins (for example, Samoa at 90 m).

Scores on held-out casts (validation / reserve; the observed P(> 1.5×) at 10–20 m is 0.012):

| Model | Brier P(> 1.5×) | Log score | Calibration | P(> 1.5×) at 10–20 m |
|---|---|---|---|---|
| Q1 (75% fit of F1) | 0.108 / 0.116 | −0.839 / −0.918 | 0.083 / 0.083 | 0.014 |
| K1 per-threshold | 0.103 / 0.115 | −1.102 / −1.185 | 0.076 / 0.068 | 0.013 |
| T0 Student-t, same terms + slope | 0.115 / 0.125 | −0.869 / −0.963 | 0.105 / 0.095 | 0.069 |
| R3ref Student-t, depth − MLD/2 (round 3) | 0.136 / 0.140 | −0.967 / −1.017 | 0.168 / 0.135 | 0.091 |

K1 vs Q1 (paired, date-clustered SE): Brier −74 ± 46 and −23 ± 44 (not clear); log score −4,004 ± 2,423 and −3,994 ± 1,714 (clearly worse).

On unseen dates (date-blocked validation, 13 dates, 117 casts), Brier scores are: Q1 0.122, K1 0.126, ordinal with MLD/2 0.131, Student-t with MLD/2 0.137.

The full write-up is [docs/STATUS_REPORT_20261203.md](../../docs/STATUS_REPORT_20261203.md).
