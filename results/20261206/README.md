# Results, 3–6 December 2026

Three phases since the 3 December status report: more mgcv tests of the ordinal F1 model (rounds 6–11), the same model in brms (round 1), and on 6 December a return to a continuous response (mgcv rounds 12–14, brms round 2). The run log is [operations/RUN_LOG_20261203_20261206.md](../../operations/RUN_LOG_20261203_20261206.md). The [project review](../../docs/PROJECT_REVIEW_20261206.md) puts all of this against the project's goal.

## Ordinal model of the enhancement bins (3–6 Dec)

Every mgcv and brms model in this phase predicted the probability that chl / surface exceeds 1.5x, 2x, 3x, 4x, 5x and 6x. Held-out casts were scored on those probabilities (Brier, RPS, log score).

- **dT by Ocean** was the only structural change that clearly helped (brms B4v vs B1v: elpd +421 ± 198 and Brier −44 ± 22 on the reserve casts).
- **Distance from shore** added no skill on held-out casts of seen dates and helped only on unseen dates. Moving every cast to 2 km from shore makes the enhancement start about 10–15 m shallower (Red Sea P(> 1.5x) at 20–40 m: +0.16 to +0.22).
- **Priors**: with sum-to-zero Region coding, default, wide and narrow priors give the same curves (within 0.03). The earlier "weak" normal(0, 2.5) prior had shrunk the Region contrasts.
- **ENSO** cannot be separated from Region: every Red Sea cast is La Niña, and El Niño occurs only in Mariana.
- **Log vs raw response** (round 7): Gaussian and Student-t on log(chl_norm + 1) are far better than on raw chl_norm.

![brms B7v, Red Sea](plots/brms_B7v_ordinal_redsea.png)

## Why the bins were dropped (6 Dec)

At 30–130 m the observed chl / surface ratio in the Red Sea has a median of 2.9–4.9x and reaches 24–31x at the 99th percentile (maximum 36–90x); 26–39% of rows there are above 6x. The top bin "> 6x" therefore lumps together a third of the Red Sea rows at those depths, and the model cannot say how large the enhancement is. Gage asked for a continuous response on all 1 m rows and the full posterior.

| Region | median | 90% | 99% | max | share > 6x |
|---|---|---|---|---|---|
| Central RS | 4.9 | 12.1 | 30.9 | 68.3 | 0.39 |
| North RS | 4.6 | 12.1 | 24.2 | 35.9 | 0.38 |
| South RS | 2.9 | 12.4 | 27.8 | 89.7 | 0.26 |
| Pacific (5 regions) | 0.9–1.5 | 1.2–3.5 | 2.1–7.0 | 3.1–14.0 | ≤ 0.02 |

![Observed, Red Sea](plots/round12_observed_redsea.png)

## Continuous model, all 1 m rows (6 Dec)

Response `y = log(chl / surface chl)`, 114,136 training rows (810 casts), scored on 108 validation and 108 reserve casts, every 1 m row.

Round 12 (mgcv):

| Model | elpd_cast val / reserve | cov90 val / reserve |
|---|---|---|
| G0 Gaussian, one spread | −5,072 / −7,511 | 0.911 / 0.908 |
| G1 + spread by Region x depth | −2,220 / −4,742 | 0.915 / 0.910 |
| **G2** G1 + AR(1) within cast | **3,997 / 3,144** | 0.912 / 0.907 |
| G2o G2, offset-only effects | 2,833 / 1,677 | 0.891 / 0.885 |
| T0 Student-t, one scale | −2,499 / −4,257 | 0.910 / 0.904 |

- Neighbouring metres are strongly correlated (lag-1 correlation of residuals 0.83). Modelling it (AR(1)) is the largest gain: +6,218 ± 756 / +7,886 ± 1,071.
- Predicted median chl / surface matches the observed median within about 10% in every Region and depth band (e.g. Central RS 80–100 m 8.0 vs 8.0, South RS 60–80 m 8.4 vs 8.5).
- The bands have the wrong shape: Pacific 90% bands are about twice too wide at 20–60 m and Red Sea bands too narrow (reserve 90% coverage 0.76 in the Red Sea).

![Round 12 G2, Red Sea](plots/round12_G2_quantiles_redsea.png)
![Round 12 G2, Pacific](plots/round12_G2_quantiles_pacific.png)

Round 13 (mgcv) let the date and cast effect SDs differ by Ocean (G3) or Region (G3r). Gains were small (G3r vs G2 +64 ± 28 / +189 ± 119) and coverage did not improve (Red Sea 60–100 m 90% coverage 0.70 on reserve). The cause is the shape of the effects: an offset plus a straight-line slope in depth (pivot 80 m) with independent SDs forces the spread between casts to be smallest at 80 m, exactly where the Red Sea DCM varies most. Round 14 replaces it with a smooth random depth profile per date and cast (running).

![Round 13 G3, Red Sea](plots/round13_G3_quantiles_redsea.png)

## Near-reef caveat

Red Sea casts are mostly far from shore (median 28–42 km). Only 4 of 79 Central RS, 6 of 55 North RS and 10 of 60 South RS casts are within 5 km (1, 3 and 1 within 2 km). Curves "at 2 km" in the Red Sea rest on the distance term's extrapolation; the Pacific regions have many near-shore casts (Equatorial 71 of 216 within 5 km).
